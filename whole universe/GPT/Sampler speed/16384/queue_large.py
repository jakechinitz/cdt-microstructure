"""Wait for all four verified 8192 endpoints, then 100000 new sweeps per chain."""
from run_large import run,here,decode,expand,sha,check
from build import prev
from pathlib import Path
import json,time,sys,msvcrt,os,threading,shutil,traceback
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from verify import gate,previous,suite
from limits import exposure
import verify30
policy=here/"large_release.json"
if not __debug__:raise RuntimeError('enable assertions')
root=here/'production'
base_main=prev.parent.parent/'Main continuation'
lanes=[(k,s) for k in (20,30) for s in ('even','hump')]
budget=100000
batch=800
lock=threading.Lock()
def stamp():return datetime.now().isoformat(timespec='seconds')
def log(*a):
 with lock:print(stamp(),*a,flush=True)
def paused():return any((d/'PAUSE').exists() for d in (here,root,prev,prev/'production',base_main,base_main/'Twenty'))
def ready():
 return all(previous(k,s,budget) is not None for k in (10,20) for s in ("even","hump"))
def setup(k,s):
 if k==30:
  seed=16384300+(s=='hump')
  p=verify30.suite/('initial_'+s+'_fast_'+str(seed))/'next.state'
  assert sha(p)==json.loads((verify30.suite/'pass.json').read_text())[s+'_seed']
  return p,seed,root/(s+str(k))
 f=previous(k,s,4800) if s=='hump' else None
 if s=='hump':assert f is not None
 return f,16384270+k,root/(s+str(k))
def engine(k):
 return json.loads(policy.read_text())['engines'][str(k)]
def preflight():
 release=json.loads(policy.read_text())
 for name,expected in release['hashes'].items():assert sha(here/name)==expected
 assert verify30.audit()==json.loads((verify30.suite/'pass.json').read_text())
 assert shutil.disk_usage(here).free>6*2**30
 assert gate()==json.loads((suite/'pass.json').read_text())
 for k,s in lanes:
  restore(k,s)
  f=here/(engine(k)+str(k))
  assert sha(f/'native.exe')==json.loads((f/'manifest.json').read_text())['exe']
 log('preflight passed',os.getpid(),'all four 8192 endpoints ready',ready())
def restore(k,s):
 source,seed,base=setup(k,s)
 done=0
 off=0 if not source else decode(expand(source.read_bytes(),k),k)[0]
 for p in sorted(base.glob('block_*.json')):
  rec=json.loads(p.read_text())
  assert rec['start']==done+off and rec['k']==k and rec['target']==16384 and rec['exe_hash']==sha(here/(engine(k)+str(k))/'native.exe')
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
  assert shutil.disk_usage(here).free>2**30
  steps=min(batch,budget-done)
  out=base/('work_%06d_%d'%(done,time.time_ns()))
  log(base.name,'starting',done,done+steps)
  r=run(out,k,steps,source=source,seed=seed,kind=engine(k))
  assert r['start']==off+done and r['end']==off+done+steps
  done+=steps
  source=out/'next.state'
  order=exposure(out)
  r.update(completed=done,offset=off,dir=out.name,finished=stamp(),orders=order)
  tmp=out/'commit.tmp'
  tmp.write_text(json.dumps(r,indent=1))
  tmp.rename(base/('block_%06d.json'%done))
  log(base.name,'verified',done,'of',budget,'wall seconds',round(r['elapsed'],2),'peak',order['max_peak'],'at least 1024',order['at_limit'],'of',order['samples'])
 return True
def guard_lane(pair):
 try:return lane(pair)
 except Exception:
  log('failure',pair,traceback.format_exc())
  raise
def status():
 print('period 30 validation', (verify30.suite/'pass.json').is_file(),'release',policy.is_file(),'8192 finished',ready(),'paused',paused())
 for k,s in lanes:
  base=root/(s+str(k))
  ps=sorted(base.glob('block_*.json'))
  print(base.name,'verified',json.loads(ps[-1].read_text())['completed'] if ps else 0,'of',budget)
def main():
 root.mkdir(exist_ok=True)
 with (root/'controller.lock').open('a+b') as f:
  f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
  log('controller',os.getpid(),'20 and 30 layers only. Waiting for both qualifications, release manifest and four completed 8192 chains.')
  while not (policy.is_file() and (verify30.suite/'pass.json').is_file()):
   if paused():return log('paused before validation')
   time.sleep(20)
  preflight()
  while not ready():
   if paused():return log('paused before launch')
   time.sleep(20)
  if paused():return log('paused before launch')
  preflight()
  if paused():return log('paused at handoff')
  log('8192 complete, releasing four 16384 chains')
  with ThreadPoolExecutor(4) as ex:ok=list(ex.map(guard_lane,lanes))
  log('complete' if all(ok) else 'paused',ok)
if __name__=='__main__':
 if sys.argv[1:]==['status']:status()
 elif sys.argv[1:]==['start']:main()
 else:raise SystemExit('use status or start')
