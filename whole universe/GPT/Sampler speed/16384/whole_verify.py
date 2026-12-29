"""Replay archived validation cases, both new stress starts, and an above-limit archive."""
from build import sha,here,save,json,Path,OFFSET,FRAME
from whole_run import check,decode,expand
from verify import previous
from limits import exposure
import time,sys,struct
if not __debug__:raise RuntimeError('checks require assertions')
suite=here/'tests'/'whole'
def read(p):return json.loads((p/'verified.json').read_text())
def valid(p):
 r=read(p)
 assert r['exe_hash']==sha(here/(r['engine']+str(r['k']))/'native.exe')
 assert r['output_hash']==sha(p/'next.state')
 check(p,r['k'],r['start'],r['end'],r['target'])
 return r
def compare(p,q):
 a,b=valid(p),valid(q)
 for key in ['k','target','start','end','pieces','input_hash','seed']:assert a[key]==b[key],key
 assert a['engine']!=b['engine']
 for ext in ['.state']+['_%07d.'%a['start']+s for s in ['vol','geom','len','bin','csv']]:
  x,y=[(d/('next'+ext)).read_bytes() for d in [p,q]]
  if ext=='.state':x=x[:144]+x[152:];y=y[:144]+y[152:]
  assert x==y,(p,q,ext)
 print('MATCH',p.name,q.name,a['start'],a['end'],a['pieces'],flush=True)
 return [sha(p/'verified.json'),sha(q/'verified.json')]
def one(p,e,k,n,src,seed,target,do):
 if do and not (p/'verified.json').exists():
  from whole_replay import run
  for _ in range(600):
   if (here/(e+str(k))/'manifest.json').exists():break
   time.sleep(1)
  run(p,k,n,source=src,seed=seed or 1272026,kind=e,target=target)
 r=read(p)
 assert r['k']==k and r['end']-r['start']==n and r['engine']==e and r['target']==target
 assert r['input_hash']==(sha(src) if src else None) and r['seed']==seed
 return p
def replay(k,name,do):
 orig=here/'tests'/('wide'+str(k))/name
 r=read(orig)
 new=one(suite/(name+'_'+str(k)),'whole',k,r['end']-r['start'],None if r['source']=='None' else Path(r['source']),r['seed'],16384,do)
 return compare(orig,new)
def pair(k,kind,do):
 if kind=='high':
  src=previous(10,'even',88800)
  raw=expand(src.read_bytes(),10)
  _,_,m,_=decode(raw,10)
  from collections import Counter
  peak=max(Counter(z for i in range(m) for z in struct.unpack_from('<5i',raw,OFFSET+i*100)).values())
  assert peak>1024
  print('Actual above-limit input peak',peak,flush=True)
 else:src=here/'stress_starts'/(kind+str(k))/'wide.state'
 pp=[one(suite/(kind+str(k)+'_'+e),e,k,10,src,None,8192 if k==10 else 16384,do) for e in ['whole','simple']]
 r=compare(*pp)
 if k==10:assert exposure(pp[0])['over_limit']>0
 return r
if __name__=='__main__':
 save(here/'whole_replay.py',(here/'whole_run.py').read_text().replace('assert k in (20,30) and','assert (k in (20,30) or (k==10 and target==8192)) and').encode())
 for k in (20,30):
  for n in ('even','stutter'):pair(k,n,True)
 pair(10,'high',True)
 print('Start and high-order pairs passed. Use whole_final.py audit for the full gate.')
