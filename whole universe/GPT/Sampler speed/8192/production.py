"""Wait for all four verified 4096 endpoints, then 100000 new sweeps per chain."""
from run import run,here,decode,expand,sha,check
from build import parent
from pathlib import Path
import json,time,sys,msvcrt,os,threading,shutil,traceback
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from verify import match
from legacy import replay
if not __debug__:raise RuntimeError('enable assertions')
root=here/'production'
prev=parent.parent/'Main continuation'
lanes=[(k,s) for k in (10,20) for s in ('even','hump')]
budget=100000
batch=800
lock=threading.Lock()
def stamp():return datetime.now().isoformat(timespec='seconds')
def log(*a):
 with lock:print(stamp(),*a,flush=True)
def paused():return any((d/'PAUSE').exists() for d in (here,root,prev,prev/'Twenty'))
def old(k,s,done):
 base=prev if k==10 else prev/'Twenty'
 t=done+(100000 if k==10 and s=='hump' else 0)
 p=base/'verified'/('%s4096_%07d.json'%(s,t))
 if not p.exists():return None
 z=json.loads(p.read_text())
 f=base/z['state']
 assert z['sweep']==t and z['completed']==done and sha(f)==z['sha256']
 assert decode(expand(f.read_bytes(),k),k)[:3]==(t,z['N0'],z['N4'])
 return f
def ready():
 return all(old(k,s,budget) is not None for k,s in lanes)
def setup(k,s):
 return (old(k,s,4100) if s=='hump' else None, 8192270+k,root/(s+str(k)))
def preflight():
 assert sha(here/'angle.dat')==sha(parent/'angle.dat')
 for k in [10,20]:
  assert old(k,'hump',4100)
  f=here/('fast%d'%k)
  assert sha(f/'native.exe')==json.loads((f/'manifest.json').read_text())['exe']
  for n in ['hump','even','restart']:
   b=here/'tests'/'suite_1798384989281650200'
   match(*(b/(n+str(k)+'_'+e) for e in ('fast','ref')))
  b=here/'tests'/'legacy_1798385306697223900'
  assert (b/('replay%d'%k)/'verified.json').exists()
  replay(b,k)
 assert shutil.disk_usage(here).free>5*2**30
 log('preflight passed',os.getpid(),'waiting for all four final 4096 checkpoints',ready())
def restore(k,s):
 source,seed,base=setup(k,s)
 done=0
 off=0 if not source else decode(expand(source.read_bytes(),k),k)[0]
 for p in sorted(base.glob('block_*.json')):
  rec=json.loads(p.read_text())
  assert rec['start']==done+off and rec['k']==k and rec['target']==8192
  assert rec['input_hash']==(sha(source) if source else None)
  if not source:assert rec['seed']==seed
  source=base/rec['dir']/'next.state'
  assert sha(source)==rec['output_hash']
  done=rec['end']-off
  assert done==rec['completed'] and done<=budget
 return source,seed,base,off,done
def lane(pair):
 k,s=pair
 source,seed,base,off,done=restore(k,s)
 base.mkdir(parents=True,exist_ok=True)
 while done<budget:
  if paused():return False
  steps=min(batch,budget-done)
  out=base/('work_%06d_%d'%(done,time.time_ns()))
  log(base.name,'starting',done,done+steps)
  r=run(out,k,steps,source=source,seed=seed)
  assert r['start']==off+done and r['end']==off+done+steps
  done+=steps
  source=out/'next.state'
  r.update(completed=done,offset=off,dir=out.name,finished=stamp())
  tmp=out/'commit.tmp'
  tmp.write_text(json.dumps(r,indent=1))
  tmp.rename(base/('block_%06d.json'%done))
  log(base.name,'verified',done,'of',budget,'wall seconds',round(r['elapsed'],2))
 return True
def status():
 for k,s in lanes:
  _,_,base=setup(k,s)
  ps=sorted(base.glob('block_*.json'))
  print(base.name,'gate',bool(old(k,s,budget)),'verified',json.loads(ps[-1].read_text())['completed'] if ps else 0,'of',budget)
def main():
 root.mkdir(exist_ok=True)
 with (root/'controller.lock').open('a+b') as f:
  f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
  preflight()
  while not ready():
   if paused():return log('paused before launch')
   time.sleep(20)
  if paused():return log('paused before launch')
  log('4096 complete, releasing four 8192 chains')
  with ThreadPoolExecutor(4) as ex:ok=list(ex.map(lane,lanes))
  log('complete' if all(ok) else 'paused',ok)
if __name__=='__main__':
 if sys.argv[1:]==['status']:status()
 elif sys.argv[1:]==['start']:main()
 else:raise SystemExit('use status or start')
