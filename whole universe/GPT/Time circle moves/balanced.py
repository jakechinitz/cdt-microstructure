"""A held-volume route diagnostic. The random compensation branch is sampled once per step,
with no retries. The earlier forced split route is only an audit path."""
from seams import *
import math,json,random,csv
def fits(s,d):
 g={}
 for a,b in C(s,2):
  t=d.get((a,b),0)
  if t and (g.setdefault(a,-t)!=-t or g.setdefault(b,t)!=t):return False
 return g and all(g.get(i,0)*g.get(j,0)!=-1 or (i,j) in d for i,j in C(s,2))
def downs(K,d):
 w=facets(K,4)
 for e,s in facets(K,2).items():
  if len(s)!=4:continue
  a=tuple(sorted(set().union(*s)-set(e)))
  if len(a)!=4 or a in w:continue
  new={tuple(sorted((*a,v))) for v in e}
  if all(fits(f,d) for f in new):
   yield e,d.get(e,0),set(s),new
def ups(K,d):
 ed=facets(K,2)
 for a,s in facets(K,4).items():
  e=tuple(sorted(set().union(*s)-set(a)))
  if e in ed:continue
  new={tuple(sorted((*b,*e))) for b in C(a,3)}
  for l in [0,1,-1]:
   if l:d[e]=l
   ok=all(fits(f,d) for f in new)
   if l:del d[e]
   if ok:yield e,l,set(s),new
def trial(i,rng,out):
 z=json.load(open(f'bridge{i}.json'));k=len(z['sequence']);m=z['change']//2
 logt=sum(math.log(float(a['ratio'])) for a in csv.DictReader(open('routes.csv')) if int(a['start'])==i and int(a['step'])<=k)
 K,d=data(Path(f'path{i}_{k}.txt'));R=K,d;first=len(K)
 logq=logt-z['logW'];delta=0
 undo=[];trace=[]
 for j in range(m):
  f=list(downs(K,d))
  if not f:print(i,'no candidates',j);return
  e,l,old,new=rng.choice(f)
  J=(K-old)|new;D=d.copy();D.pop(e,None)
  if verify(J,D,dirty_faces(old|new))[0]!='ok':
   print(i,'causality rejected at',j);return
  b=list(ups(J,D));assert (e,l,new,old) in b
  delta+=math.log(len(f)/len(b));undo.append((e,l,new,old));K,d=J,D
  trace.append([i,j+1,len(K),*e,l,len(f),len(b),delta])
 assert verify(K,d)[0]=='ok' and len(K)==first-z['change']
 fn=Path(f'paid{i}.txt');store(fn,K,d);a=lengths(fn)
 orig=data(Path(z['source']))
 assert len(K)==len(orig[0]) and len(facets(K,1))-len(facets(orig[0],1))==k
 for e,l,old,new in reversed(undo):
  K=(K-old)|new
  if l:d[e]=l
 assert (K,d)==R
 out.writerows(trace)
 print(i,'route',k,m,'length',z['prior'],a['shortest'],a['timelike_loop'],'log split q',logq,'flip q',delta,'ln W',k*math.log(4),'A',min(1,math.exp(k*math.log(4)+delta+logq)),flush=True)
if __name__=='__main__':
 with open('compensation.csv','x',newline='') as f:
  out=csv.writer(f);out.writerow(['start','step','volume','x','y','arrow','choices_forward','choices_reverse','log_ratio'])
  for i in (3,6,0):trial(i,random.Random(1835+i),out)
