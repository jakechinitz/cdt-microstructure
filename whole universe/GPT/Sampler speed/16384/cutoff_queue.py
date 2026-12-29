"""Run the one paired comparison before handing off to the sealed 16k queue."""
import json,os,time,sys,msvcrt,traceback
from concurrent.futures import ThreadPoolExecutor
from build import here,prev,save,sha
from control_replay import run,expand,check
from whole_control import control
from whole_final import tree
from verify import previous
import queue_whole as release
q=release.q
root=here/'cutoff8192'
old=prev/'production'/'even10'
arms=('guarded','whole')
seed=8192280
def inputs():
 assert q.budget==100000 and q.batch==800
 assert sha(here/'angle.dat')==sha(prev/'angle.dat')
 assert json.loads((old/'block_000800.json').read_text())['seed']==seed
 g=tree(here/'guarded10')
 w=tree(here/'whole10')
 ref=tree(here/'fast10')
 assert g['source']==w['source']=='fast10' and set(g['files'])==set(w['files'])==set(ref['files'])
 for name in g['files']:
  a=(here/'guarded10'/name).read_text()
  b=(here/'whole10'/name).read_text()
  assert a==control((here/name).name,(here/'fast10'/name).read_text())
  assert a==b.replace('#define CAP PATCH_MAX','#define CAP 1024').replace('n>PATCH_MAX','n>1024'),name
 files=['control_replay.py','CUTOFF_REPLAY.md','cutoff_queue.py','whole_release.json','angle.dat',
        'guarded10/native.exe','guarded10/manifest.json','whole10/native.exe','whole10/manifest.json']
 return {f:sha(here/f) for f in files}
def archive_match(folder,end):
 src=previous(10,'even',end)
 assert src is not None,end
 x=expand(src.read_bytes(),10);y=(folder/'next.state').read_bytes()
 assert x[:144]==y[:144] and x[152:]==y[152:],('archive state',end)
 for ext in ['vol','bin','csv','len','geom']:
  f='next_%07d.'%(end-q.batch)+ext
  assert (folder/f).read_bytes()==(src.parent/f).read_bytes(),('archive',end,ext)
def rows(e):
 folder=root/e
 return [json.loads(f.read_text()) for f in sorted(folder.glob('block_*.json'))]
def restore(e,deep=False):
 src=None;end=0
 for r in rows(e):
  assert r['engine']==e and r['target']==8192 and r['k']==10 and r['start']==end
  assert r['exe_hash']==sha(here/(e+'10')/'native.exe') and r['end']==end+q.batch
  assert r['input_hash']==(sha(src) if src else None) and r['seed']==(None if src else seed)
  end=r['end'];folder=root/e/r['dir'];src=folder/'next.state'
  assert sha(src)==r['output_hash'] and end<=q.budget
  if deep:
   check(folder,10,end-q.batch,end,8192)
   if e=='guarded':archive_match(folder,end)
 return src,end
def lane(e):
 folder=root/e;folder.mkdir(exist_ok=True)
 src,end=restore(e)
 while end<q.budget:
  if q.paused() or (root/'PAUSE').exists():return False
  assert q.shutil.disk_usage(here).free>6*2**30
  out=folder/('work_%06d_%d'%(end,time.time_ns()))
  while e=='guarded' and not (old/('block_%06d.json'%(end+q.batch))).exists():
   if q.paused() or (root/'PAUSE').exists():return False
   time.sleep(10)
  q.log('8192',e,end,end+q.batch)
  r=run(out,10,q.batch,source=src,seed=seed,target=8192,kind=e)
  assert r['start']==end and r['end']==end+q.batch
  end=r['end'];src=out/'next.state'
  if e=='guarded':archive_match(out,end)
  r.update(dir=out.name,finished=q.stamp(),archive_match=(True if e=='guarded' else None))
  temp=out/'commit.tmp';temp.write_text(json.dumps(r,indent=1))
  temp.rename(folder/('block_%06d.json'%end))
  q.log('8192',e,'verified',end,'archive match',r['archive_match'],'seconds',round(r['elapsed'],1))
 return True
def worker(e):
 try:return lane(e)
 except Exception:
  q.log('ERROR',e,traceback.format_exc())
  (root/'PAUSE').touch(exist_ok=True)
  raise
def main():
 root.mkdir(exist_ok=True)
 with (q.root/'controller.lock').open('a+b') as f:
  f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
  q.log('paired controller',os.getpid())
  q.preflight()
  assert inputs()==json.loads((root/'inputs.json').read_text())
  if not (root/'complete.json').exists():
   assert not any(q.root.glob('*/block_*.json'))
   assert all(previous(k,s,100000) is not None for k,s in [(10,'hump'),(20,'even'),(20,'hump')])
   with ThreadPoolExecutor(2) as ex:ok=list(ex.map(worker,arms))
   if not all(ok):return q.log('paired replay paused')
  results={}
  for e in arms:
   p,t=restore(e,deep=True);assert t==100000
   results[e]=sha(p)
  save(root/'complete.json',json.dumps(results,indent=1).encode())
  q.log('Both replays verified through 100000. Handing off to original four lanes.')
 if not (root/'PAUSE').exists() and not q.paused():q.main()
if __name__=='__main__':
 if sys.argv[1:]==['start']:main()
 elif sys.argv[1:]==['seal']:
  assert q.paused() and not any(q.root.glob('*/block_*.json'))
  q.preflight();save(root/'inputs.json',json.dumps(inputs(),indent=1).encode())
 elif sys.argv[1:]==['status']:
  for e in arms:
   r=rows(e);print('8192 replay',e,r[-1]['end'] if r else 0,'of 100000')
  print('paired release', (root/'complete.json').exists(),'replay hold',(root/'PAUSE').exists())
  q.status()
 else:raise SystemExit('use seal, status or start')
