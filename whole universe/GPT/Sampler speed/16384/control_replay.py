"""Private 16384 block runner. Output goes to a new directory. No live manifests."""
from build import here,FRAME,OLD,OFFSET,size,sha
import sys,os,subprocess as sp,struct,hashlib,math,csv,time,json,argparse
from pathlib import Path
def expand(raw,k):
 if len(raw)==size(k,OLD):
  at=OFFSET+100*OLD
  raw=raw[:at]+bytes((FRAME-OLD)*100)+raw[at:]
 assert len(raw)==size(k),'checkpoint length or period mismatch'
 return raw
def decode(raw,k):
 assert len(raw)==size(k)
 n,m=struct.unpack_from('<ii',raw,152)
 assert 0<n<=30000 and 0<m<=FRAME
 v=struct.unpack_from('<%di'%k,raw,OFFSET+FRAME*100)
 assert min(v)>0 and sum(v)==m
 t=struct.unpack_from('<q',raw)[0]
 assert t>=0 and t%10==0 and t<2**31-10000
 return t,n,m,v
def check(out,k,start,end,target):
 out=Path(out)
 result=(out/'next.state').read_bytes()
 t,n,m,bins=decode(result,k)
 assert t==end
 prefix=out/('next_%07d'%start)
 for ext,stride in [('vol',10),('csv',100),('geom',100),('len',100)]:
  rr=list(csv.reader(prefix.with_suffix('.'+ext).read_text().splitlines()))
  assert [int(r[0]) for r in rr]==list(range((start//stride+1)*stride,end+1,stride))
  if ext=='vol':
   v={int(r[0]):r for r in rr}
   for r in rr:
    sizes=list(map(int,r[5:]));N=int(r[1])
    assert len(sizes)==k and min(sizes)>0 and sum(sizes)==N
    a=sum(x*complex(math.cos(math.tau*j/k),math.sin(math.tau*j/k)) for j,x in enumerate(sizes))
    assert abs(abs(a)/N-float(r[3]))<5.01e-6
   assert bins==tuple(sizes) and n==int(v[t][2]) and m==int(v[t][1])
  else:
   for r in rr:
    u=v[int(r[0])];N=int(u[1]);points=int(u[2])
    if ext=='len':assert int(r[1])==points==len(r)-2 and min(map(int,r[2:]))>=3
    if ext=='csv':assert r[1:3]==u[1:3] and r[3]==u[4]
    if ext=='geom':
     c=list(map(int,r[7:]))
     assert not c[0] and sum(c[:6])==N and sum(c[6:])==2*(N+points)
     assert int(r[1])==N and abs(float(r[2])-(math.log(4)*points-.8*N-.02*(N-target)**2))<1.e-6
 data=prefix.with_suffix('.bin').read_bytes();pos=0
 for sw in range((start//200+1)*200,end+1,200):
  t1,m1=struct.unpack_from('<ii',data,pos);assert t1==sw and m1==int(v[sw][1])
  pos+=8+30*m1
 assert len(data)==pos
 return m
def run(out,k,length,source=None,target=16384,kind='fast',seed=1272026):
 if not __debug__:raise RuntimeError('validation requires assertions')
 assert (k in (20,30) or (k==10 and target==8192)) and kind in ('ref','fast','wide','memo','both','proof','whole','simple','guarded')
 assert target in (8192,16384) and 0<length<=5000 and length%10==0 and 0<seed<2**31
 folder=here/(kind+str(k));exe=folder/'native.exe'
 h=sha(exe);assert h==json.loads((folder/'manifest.json').read_text())['exe']
 env=os.environ.copy()
 for key in ['KK','DD','LL']:env.pop(key,None)
 p=Path(out).resolve()
 if source is None:
  start=0;old=None;infile='-';raw=None
 else:
  source=Path(source).resolve(strict=True);r=source.read_bytes();old=hashlib.sha256(r).hexdigest()
  if len(r)==size(k,OLD):assert struct.unpack_from('<i',r,156)[0]<=OLD
  raw=expand(r,k);start,n,m,bins=decode(raw,k)
  assert m<=target+target//4
  infile='input.state'
 p.mkdir(exist_ok=False,parents=True)
 (p/'angle.dat').write_bytes((here/'angle.dat').read_bytes())
 if raw is not None:(p/infile).write_bytes(raw)
 shape={16384:{20:14,30:11},8192:{10:14,20:10}}[target][k]
 args=[str(exe),'next','='+str(shape),str(seed),'1e9',str(start+length),str(target),'1',infile]
 print('starting',p.name,start,length,flush=True)
 clock=time.perf_counter()
 with (p/'driver.err').open('xb') as f:
  sp.run(args,cwd=p,check=True,stdin=sp.DEVNULL,stdout=sp.DEVNULL,stderr=f,env=env,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 elapsed=time.perf_counter()-clock
 m=check(p,k,start,start+length,target)
 rec=dict(start=start,end=start+length,k=k,target=target,pieces=m,exe_hash=h,source=str(source),input_hash=old,
          engine=kind,seed=seed if not raw else None,elapsed=elapsed,output_hash=sha(p/'next.state'))
 with (p/'verified.json').open('x') as f:json.dump(rec,f,indent=1)
 print('verified',p.name,m,'pieces',round(elapsed,1),'seconds',flush=True)
 return rec
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('out');a.add_argument('--layers',type=int,required=True,choices=[10,20])
 a.add_argument('--sweeps',type=int,required=True)
 g=a.add_mutually_exclusive_group(required=True)
 g.add_argument('--checkpoint');g.add_argument('--even-seed',type=int)
 opts=a.parse_args()
 run(opts.out,opts.layers,opts.sweeps,opts.checkpoint,seed=opts.even_seed if opts.even_seed is not None else 1272026)
