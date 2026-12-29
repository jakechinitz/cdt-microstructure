"""Read-only selection of source states. Time each child process, compare before recording."""
import ctypes as ct,time,sys,json,subprocess as sp,os
from build import here,sha,save,Path
from run_large import decode,check
lab=here/'timings'
def input_state(k,s):
 if k==20:
  return here/'tests'/'validation'/('hump20_fast' if s=='hump' else 'restart20_fast')/'next.state'
 if k==30:return here/'tests'/'period30'/(s+'10_fast')/'next.state'
 raise ValueError(k)
def compare(a,b):
 for ext in ['state','vol','bin','csv','geom','len']:
  p,=a.glob('next*.'+ext)
  x=p.read_bytes();y=(b/p.name).read_bytes()
  if ext=='state':x=x[:144]+x[152:];y=y[:144]+y[152:]
  assert x==y,(a,b,ext)
def trial(k,s,version,length,rep=0):
 key=f'{s}{k}_{length}_{rep}'
 folder=lab/key
 p=folder/version
 f=input_state(k,s)
 exe=here/(version+str(k))/'native.exe'
 assert sha(exe)==json.loads((exe.parent/'manifest.json').read_text())['exe']
 t=decode(f.read_bytes(),k)[0]
 if not (p/'time.json').exists():
  p.mkdir(parents=True,exist_ok=False)
  save(p/'angle.dat',(here/'angle.dat').read_bytes())
  args=[str(exe),'next','=11' if k==30 else '=14','1272026','1e9',str(t+length),'16384','1',str(f)]
  start=time.perf_counter()
  with (p/'driver.err').open('xb') as err:
   with sp.Popen(args,cwd=p,stderr=err,stdin=sp.DEVNULL,stdout=sp.DEVNULL,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,env={k:v for k,v in os.environ.items() if k not in ['DD','LL','KK']}) as proc:
    proc.wait()
    times=[ct.c_ulonglong() for _ in range(4)]
    assert ct.windll.kernel32.GetProcessTimes(ct.c_void_p(int(proc._handle)),*(ct.byref(x) for x in times))
    cpu=(times[2].value+times[3].value)*1e-7
  elapsed=time.perf_counter()-start
  if proc.returncode:raise RuntimeError(version,proc.returncode,(p/'driver.err').read_text()[-300:])
  check(p,k,t,t+length,16384)
  if (folder/'fast'/'time.json').exists():compare(folder/'fast',p)
  save(p/'time.json',json.dumps(dict(cpu=cpu,wall=elapsed,source=sha(f),exe=sha(exe),out=sha(p/'next.state'),version=version),indent=1).encode())
 r=json.loads((p/'time.json').read_text())
 assert r['source']==sha(f) and r['exe']==sha(exe) and r['out']==sha(p/'next.state')
 print(key,version,'CPU %.3f, wall %.1f'%(r['cpu'],r['wall']),flush=True)
 return r
def test(k,s,length,rep,versions):
 times={v:trial(k,s,v,length,rep) for v in versions}
 d=lab/f'{s}{k}_{length}_{rep}'
 if 'fast' not in times:times['fast']=trial(k,s,'fast',length,rep)
 for v in versions:
  if v!='fast':compare(d/'fast',d/v)
 print('exact match',s,k,'ratios', {v:round(times['fast']['cpu']/times[v]['cpu'],3) for v in versions},flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('assertions required')
 for s in sys.argv[2].split(','):test(int(sys.argv[1]),s,int(sys.argv[3]),int(sys.argv[4]),sys.argv[5].split(','))
