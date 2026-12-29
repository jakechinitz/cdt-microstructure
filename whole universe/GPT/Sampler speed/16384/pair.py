import time,sys,json
from run import run,here,Path,sha,check,expand,decode
from build import parent,prev,save
def match(p,q):
 a,b=[json.loads((f/'verified.json').read_text()) for f in (p,q)]
 for field in ['k','target','start','end','pieces','input_hash','seed']:assert a[field]==b[field],field
 assert a['engine']!=b['engine']
 for f,r in [(p,a),(q,b)]:
  assert r['output_hash']==sha(f/'next.state')
  check(f,r['k'],r['start'],r['end'],r['target'])
 for suffix in ['.state']+['_%07d.'%a['start']+e for e in ('vol','geom','len','bin','csv')]:
  x,y=[(f/('next'+suffix)).read_bytes() for f in (p,q)]
  if suffix=='.state':x=x[:144]+x[152:];y=y[:144]+y[152:]
  assert x==y,(p,q,suffix)
 print('MATCH',p.name,q.name,'end',a['end'],'N4',a['pieces'],flush=True)
def case(root,k,shape,steps,source=None):
 prefix=shape+str(k)
 paths=[root/(prefix+'_'+e) for e in ['fast','ref']]
 for p,kind in zip(paths,['fast','ref']):
  if not (p/'verified.json').exists():
   run(p,k,steps,source=source,kind=kind,seed=810361+k)
 match(*paths)
 return paths[0]/'next.state'
