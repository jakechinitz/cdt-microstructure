from measure import *
from collections import deque
from math import gcd
q=Path('../../Free webs 2026-12-26/Whole universe/Splitting and held time')
def count(p):
 K,d=data(p);assert verify(K,d)[0]=='ok'
 # Integer cocycle via a different spanning tree and exact integer elimination.
 adj=defaultdict(set)
 for s in K:
  for u,v in C(s,2):adj[u].add(v);adj[v].add(u)
 nodes=sorted(adj);stack=[nodes[0]];used=set(stack);skip=set()
 while stack:
  v=stack.pop()
  for u in sorted(adj[v]-used):
   used.add(u);skip.add(edge(v,u));stack.append(u)
 edges=sorted({edge(x,y) for x in adj for y in adj[x]}-skip,reverse=True)
 ix={e:i for i,e in enumerate(edges)}
 piv={}
 for a,b,c in sorted(facets(K,3),reverse=True):
  r={ix[e]:k for e,k in [((a,b),1),((a,c),-1),((b,c),1)] if e in ix}
  while r:
   v=max(r);p0=r[v]
   if v not in piv:
    g=gcd(*r.values())*(1 if p0>0 else -1);piv[v]={h:i//g for h,i in r.items()};break
   H=piv[v];r={h:v for h in H.keys()|r.keys() if (v:=H[max(H)]*r.get(h,0)-H.get(h,0)*p0)}
 from fractions import Fraction
 f=set(range(len(ix)))-piv.keys();assert len(f)==1
 vv={f.pop():Fraction(1)}
 for i,H in sorted(piv.items()):vv[i]=-sum((v*vv[j] for j,v in H.items() if j!=i),Fraction(0))/H[i]
 from math import lcm
 factor=lcm(*(v.denominator for v in vv.values()))
 Z={e:int(vv[i]*factor) for e,i in ix.items()}
 def label(x,y):return (1 if x<y else -1)*Z.get(edge(x,y),0)
 assert gcd(*Z.values())==1
 assert all(label(x,y)+label(y,z)==label(x,z) for x,y,z in facets(K,3))
 def period(directed):
  best=40;w=[]
  for origin in nodes:
   Q=deque([(origin,0,0)]);came={(origin,0):None}
   while Q:
    x,l,dd=Q.popleft()
    if dd+1>=best:break
    for y in sorted(adj[x]):
     if directed and sg(d,x,y)!=1:continue
     r=l+label(x,y)
     if (y,r) in came:continue
     came[y,r]=(x,l)
     if y==origin and abs(r)==1:
      best=dd+1;v=(y,r);w=[]
      while v is not None:w.append(v[0]);v=came[v]
      w.reverse();break
     Q.append((y,r,dd+1))
  assert w
  return best,w
 return (len(K),period(False),period(True))
if __name__=='__main__':
 for p in sorted(q.glob('web*txt')):print(p,count(p))
