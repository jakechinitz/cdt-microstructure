from pathlib import Path
import sys,csv
sys.path.insert(0,str(Path('../Time circle moves').resolve()))
from seams import *
from stats import rhat
from audit import inputs
import numpy as np
def checktrace():
 for r in csv.DictReader(sorted(open('traces.csv'),key=lambda s:not s.startswith('id,'))):
  i,sp,k,x,y,b,hs,ht=(int(r[key]) for key in ['id','spatial','k','x','y','B','hS','hT'])
  base=data(inputs()[i-10]);child=data(Path(f'trace{i}_{sp}_{k}.txt'))
  S,U=(base,child) if sp else (child,base)
  assert all(verify(K,d)[0]=='ok' for K,d in (S,U))
  assert len(S[0])==len(U[0]) and facets(S[0],1).keys()==facets(U[0],1).keys()
  assert len(facets(S[0],1)[y,])==hs and len(facets(U[0],1)[y,])==ht
  assert sg(U[1],x,y)==1 and not sg(S[1],x,y)
  assert all(y in s or x in s for s in U[0]^S[0])
  assert all(y in e or x in e for e in U[1].keys()^S[1].keys())
  parent={tuple(sorted(x if v==y else v for v in s)) for s in U[0] if not(x in s and y in s)}
  delta=len(S[0])-len(parent)
  D={e:v for e,v in U[1].items() if y not in e}
  for e,v in U[1].items():
   if y in e and x not in e:
    a=next(z for z in e if z!=y)
    D[edge(x,a)]=sg(U[1],y,a)*(1 if x<a else -1)
  assert verify(parent,D)[0]=='ok'
  choices=[f for f,l in facets(parent,k).items() if x in f and (k-1)*len(l)==delta and not any(e in D for e in C(f,2))]
  assert b==len(choices)
  assert sum({s for s in parent if not set(f)<=set(s)}|{tuple(sorted((set(s)-{v})|{y})) for s in facets(parent,k)[f] for v in f}==S[0] for f in choices)==1
  assert abs(float(r['A'])-(ht*k/(hs*b))**(1 if sp else -1))<1e-10
 print('Independent traces pass')
def group(t,sw,seed,prefix="p"):
 with open(f'metrics{t}_{seed}.csv','x',newline='') as f:
  w=None
  for m in [1,0]:
   series=[]
   for s in [0,3,6]:
    n=f'{prefix}{t}_{s}_{sw}_{m}_{seed}'
    a=np.genfromtxt(n+'.csv',delimiter=',',names=True)
    l=np.genfromtxt(n+'_log.csv',delimiter=',',names=True)
    b=a[len(a)//2+1:];series.append(b)
    ls=[];arr=[]
    for step in range(sw//10,sw+1,sw//10):
     p=Path(f'{n}_{step}.txt')
     K,d=data(p);assert verify(K,d)[0]=='ok'
     v=facets(K,1);r=a[step//20]
     assert (len(K),len(v),max(map(len,v.values())))==(r['N4'],r['N0'],r['peak'])
     z=lengths(p);ls.append(z['shortest']);arr.append(z['timelike_loop'])
    r=dict(enabled=m,start=s,**{k:np.mean(b[k]) for k in ['N4','density','share','distance']},**{k:int(l[k][-1]) for k in l.dtype.names[-6:]},odd=' '.join(map(str,ls)),arrows=' '.join(map(str,arr)))
    if w is None:w=csv.DictWriter(f,fieldnames=r);w.writeheader()
    w.writerow(r);f.flush()
    print(m,s,ls,arr,'changes',sum(list(r.values())[6:12]),'vol %.0f peak %.3f dist %.2f'%(r['N4'],r['share'],r['distance']),flush=True)
   print(m,'Rhat',*[round(rhat(np.array(series)[k]),2) for k in ['N4','density','share','distance']])
if __name__=='__main__':
 checktrace()
 if len(sys.argv)>1:group(*map(int,sys.argv[1:]))
