"""Matched windows on committed replay blocks only. Optional --refresh caches frame statistics."""
from cutoff_queue import arms,root,rows,q,prev,sha,save,json,sys
from pathlib import Path
import os,csv
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,str(q.base_main/'Twenty'))
sys.path.insert(0,str(q.base_main/'Stutter'))
from stutter import one,frames
from scores import score,stat
from width import fw
import numpy as np
def block(e,r):
 d=root/e/r['dir']
 assert sha(d/'next.state')==r['output_hash']
 pre=d/('next_%07d'%r['start'])
 return pre
def read_cache(pre):
 p=root/'summaries'/(sha(pre.with_suffix('.bin'))+'.json')
 if not p.exists():
  data=[]
  for sweep,b in frames([pre.with_suffix('.bin')]):
   m,_,_=one(b,10)
   data.append([sweep,*map(float,score(m)),int(m.max())])
  assert len(data)==4
  save(p,json.dumps(data).encode())
 return json.loads(p.read_text())
def read(r,e,metrics):
 rows=[];v=[];c=[]
 for rec in r:
  pre=block(e,rec)
  if metrics:rows.extend(read_cache(pre))
  with pre.with_suffix('.vol').open() as f:
   for x in csv.reader(f):
    c.append(tuple(x))
    v.append([int(x[0]),int(x[4]),*map(int,x[5:])])
 return rows,v,c
def report(data,v,lo,hi):
 w=np.array([x for x in v if lo<x[0]<=hi])
 H=fw(w[:,2:])
 print('window',(lo,hi),'width %.3f'%H.mean(),'peak',w[:,1].max(),'at/above 1024 %.1f%%'%(100*(w[:,1]>=1024).mean()))
 if data:
  z=np.array([x for x in data if lo<x[0]<=hi])
  print('  saved frames',len(z),'mean T/amplitude/rank/negative share',np.round(z[:,1:5].mean(0),4),'T mean/SE/ESS',stat(z[:,1]))
def main():
 rec=[rows(e) for e in arms];n=min(map(len,rec))
 if not n:return print('Waiting for a verified pair of blocks')
 end=n*800
 data=[read(r[:n],e,'--refresh' in sys.argv) for r,e in zip(rec,arms)]
 assert all(r['archive_match'] for r in rec[0][:n])
 print('Paired through',end,'guarded matches the archive')
 print('First different volume/peak row',next((int(a[0]) for a,b in zip(data[0][2],data[1][2]) if a!=b),None))
 for j in range(n):
  a,b=[block(e,r[j]).parent.joinpath('next.state').read_bytes() for e,r in zip(arms,rec)]
  if a[:144]!=b[:144] or a[152:]!=b[152:]:
   print('First different checkpoint (elapsed field excluded)',800*(j+1));break
 else:print('Same checkpoints so far')
 for e,(d,v,c) in zip(arms,data):
  assert [r[0] for r in v]==list(range(10,end+1,10))
  if d:assert [r[0] for r in d]==list(range(200,end+1,200))
  print(e)
  if '--all' in sys.argv:
   for x in range(0,end-9999,10000):report(d,v,x,x+10000)
  report(d,v,max(0,end-10000),end)
  if end==100000:report(d,v,2*end//3,end)
if __name__=='__main__':main()
