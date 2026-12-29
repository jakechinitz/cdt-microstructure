from pathlib import Path
import csv, json,os,time,ctypes,msvcrt,sys
os.chdir(Path(__file__).resolve().parent)
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
if os.name=='nt':assert ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1),0x40)
import numpy as np
import stutter
from scores import score,summary,compare
src=Path('../../../Free webs 2026-12-26/Whole universe')
base=Path('..')
names=['thin','spread','contactA','contactB']
def series():
 for n in names:
  yield n+'1024',10,0,sorted((src/'Long mixed run/data').glob(n+'_*.bin')),500
 for d,root in [(10,base),(20,base/'Twenty')]:
  for tg in ([2048,4096] if d==10 else [4096]):
   for s in ['even','hump']:
    n=s+str(tg);offset=100000 if d==10 and s=='hump' else 0
    paths=[];end=offset
    if tg==2048:
     end=int.from_bytes((base/'seeds'/(n+'.state')).read_bytes()[:8],'little')
     paths=sorted(p for p in (src/'Bigger webs/data').glob(n+'_*.bin') if int(p.stem.split('_')[1])<end)
    for file in sorted((root/'verified').glob(n+'_*.json')):
     r=json.loads(file.read_text());assert r['begin']==end
     paths.append(root/(r['state'][:-6]+'_%07d.bin'%end));end=r['sweep']
    yield n+'x'+str(d),d,offset,paths,(end-offset)//200
 for n in ('stress','reference'):
  paths=[];end=0
  for file in sorted(Path('verified').glob(n+'_*.json')):
   r=json.loads(file.read_text());assert end==r['begin']
   paths.append(Path(r['bin']));end=r['sweep']
  yield n,10,0,paths,end//200
def direct(a,d=10):
 # Independent exact-slice reconstruction from edge increments; no dual traversal.
 v,idx=np.unique(a[:,:5],return_inverse=True);k=idx.reshape(-1,5)
 dg=np.bincount(k.ravel())
 pairs=a[:,5:9];delta=np.column_stack([np.zeros(len(k),dtype=int),pairs])
 assert np.all(np.ptp(delta,axis=1)==1)
 for z,(i,j) in enumerate(stutter.combinations(range(5),2)):
  assert np.array_equal(delta[:,j]-delta[:,i],a[:,5+z])
 t=np.full(len(v),-1,dtype=int);t[0]=0
 for _ in range(len(v)):
  if t.min()>=0:break
  mask=t[k]>=0
  keep=mask.any(1)
  r=np.where(keep)[0];j=mask[keep].argmax(1)
  t[k[keep]]=(t[k[r,j],None]+delta[keep]-delta[r,j,None])%d
 assert t.min()>=0 and np.all((t[k]-t[k[:,0],None]-delta)%d==0)
 m=np.zeros(d,int);np.maximum.at(m,t,dg)
 return m
def inspect(n,d,off,files,count):
 cache=Path('readings')/(n+'.jsonl')
 pairs=[json.loads(l) for l in cache.read_text().splitlines()] if cache.exists() else []
 done={e['path'] for e in pairs};changed=False
 for p in files:
  if str(p) in done:continue
  rows=[];size=0
  for i,a in stutter.frames([p]):
   size+=8+30*len(a)
   m,f,pk=stutter.one(a,d)
   if n in ('stress','reference'):
    q=direct(a,d)
    assert any(np.array_equal(np.roll(q,j),m) for j in range(d))
   j=int(np.argmax(m));tf=np.log((f[(j-1)%d]+f[(j+1)%d]+1.e-9)/(f[(j-2)%d]+f[(j+2)%d]+1.e-9))
   rows.append([i-off,*score(m),tf,pk,*m])
  assert size==p.stat().st_size,p
  e=dict(path=str(p),rows=rows)
  with cache.open('a') as h:h.write(json.dumps(e)+'\n')
  pairs.append(e);changed=True
 data=[r for e in pairs for r in e['rows']]
 assert [r[0] for r in data]==list(range(200,count*200+1,200)),(n,len(data),count)
 if len(data)<9:return None
 r=summary(n,[line[1:5] for line in data],show=changed and (len(data)==500 or len(data)<300))
 r['frames']=len(data)
 return r
def main():
 Path('readings').mkdir(exist_ok=True)
 with open('track.lock','a+b') as f:
  f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
  while True:
   out={}
   for n,d,off,files,count in series():
    r=inspect(n,d,off,files,count)
    if r:out[n]=r
   finished=len(out)==12 and all(r['frames']==500 for r in out.values())
   if 'reference' in out and 'stress' in out:
    out['contrast_SE']=compare(out['stress'],out['reference'])
   snap=Path('readings')/('summary_'+str(sum(z.get('frames',0) for z in out.values()))+'.json')
   if not snap.exists():
    with snap.open('x') as g:json.dump(out,g,indent=1)
   if finished or Path('STOP_TRACKING').exists() or '--once' in sys.argv:break
   time.sleep(135)
if __name__=='__main__':main()
