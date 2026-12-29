import time,sys,json
from run import run,here,Path,sha,check,expand,decode
from build import parent,save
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
   run(p,k,steps,source=source,kind=kind,seed=601372+k)
 match(*paths)
 return paths[0]/'next.state'
def source(k):
 folder=parent.parent/'Main continuation'
 if k==20:folder=folder/'Twenty'
 stamp=30500+(100000 if k==10 else 0)
 r=json.loads((folder/'verified'/('hump4096_%07d.json'%stamp)).read_text())
 f=folder/r['state'];assert r['completed']==30500 and sha(f)==r['sha256']
 p=here/'fixtures'/('hump%d.state'%k)
 save(p,f.read_bytes());return p
if __name__=='__main__':
 results=here/'tests'/('suite_'+str(time.time_ns()) if len(sys.argv)==1 else sys.argv[1])
 print(results,flush=True)
 for k in (20,10):
  case(results,k,'hump',100,source(k))
  path=case(results,k,'even',10)
  case(results,k,'restart',90,path)
 print('All six comparisons passed',flush=True)
