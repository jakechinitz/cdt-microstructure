"""Advance a private copy from an explicit native checkpoint. Never joins the active queue."""
from pathlib import Path
import sys,os,time,struct,json,subprocess as sp,hashlib,argparse,csv,math
HERE=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def advance(source,out,length,target):
 if not __debug__:raise RuntimeError('Run without -O so validation is enabled')
 source=Path(source).resolve(strict=True);out=Path(out).resolve()
 raw=source.read_bytes()
 bins={720304:10,720344:20}[len(raw)]
 assert min(struct.unpack_from('<%di'%bins,raw,720160))>0
 start=struct.unpack_from('<q',raw)[0];end=start+length
 assert start>=0 and start%10==0 and length>0 and length%10==0 and length<=5000
 assert target in (2048,4096) and (bins==10 or target==4096)
 if target==2048:assert struct.unpack_from('<i',raw,156)[0]<2400
 exe=HERE/('fast%d'%bins)/'test.exe'
 out.mkdir(exist_ok=False,parents=True)
 (out/'angle.dat').write_bytes((HERE/'angle.dat').read_bytes())
 (out/'input.state').write_bytes(raw)
 env=os.environ.copy()
 for name in ['LL','KK','DD']:env.pop(name,None)
 cmd=[str(exe),'next','=7','7123','1e9',str(end),str(target),'1','input.state']
 t=time.perf_counter()
 with (out/'driver.err').open('xb') as f:
  sp.run(cmd,check=True,cwd=out,env=env,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,stderr=f,stdout=sp.DEVNULL,stdin=sp.DEVNULL)
 elapsed=time.perf_counter()-t
 dest=out/'next.state';result=dest.read_bytes()
 assert len(result)==len(raw) and struct.unpack_from('<q',result)[0]==end
 prefix='next_%07d.'%start
 for ext,freq in [('vol',10),('csv',100),('geom',100)]:
  data=list(csv.reader((out/(prefix+ext)).read_text().splitlines()))
  assert [int(r[0]) for r in data]==list(range((start//freq+1)*freq,end+1,freq))
  if ext=='vol':
   v={int(r[0]):r for r in data}
   for r in data:
    sizes=list(map(int,r[5:]))
    assert len(sizes)==bins and min(sizes)>0 and sum(sizes)==int(r[1])
    a=sum(x*complex(math.cos(2*math.pi*j/bins),math.sin(2*math.pi*j/bins)) for j,x in enumerate(sizes))
    assert abs(abs(a)/sum(sizes)-float(r[3]))<5.01e-6
   assert list(struct.unpack_from('<%di'%bins,result,720160))==sizes
   assert struct.unpack_from('<ii',result,152)==(int(v[end][2]),int(v[end][1]))
  else:
   for row in data:
    m=int(row[1]);r=v[int(row[0])]
    assert int(r[1])==m
    if ext=='csv':assert row[2]==r[2] and row[3]==r[4]
    else:assert int(row[7])==0 and abs(float(row[2])-(math.log(4)*int(r[2])-.8*m-.02*(m-target)**2))<1e-6
 b=(out/(prefix+'bin')).read_bytes();i=0
 for sw in range((start//200+1)*200,end+1,200):
  num,size=struct.unpack_from('<ii',b,i)
  assert num==sw and size==int(v[sw][1])
  i+=8+size*30
 assert i==len(b)
 z=dict(source=str(source),input_hash=sha(out/'input.state'),output_hash=sha(dest),exe_hash=sha(exe),
        bins=bins,target=target,start=start,length=length,end=end,elapsed=elapsed,stem=str(out/'next'))
 with (out/'verified.json').open('x') as f:json.dump(z,f,indent=2)
 return z
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('checkpoint');p.add_argument('new_directory')
 p.add_argument('--target',required=True,type=int,choices=[2048,4096])
 p.add_argument('--sweeps',required=True,type=int)
 a=p.parse_args();print(json.dumps(advance(a.checkpoint,a.new_directory,a.sweeps,a.target),indent=2))
