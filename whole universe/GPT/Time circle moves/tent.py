from pathlib import Path
import sys,itertools as it
sys.path.insert(0,str(Path('../Corrected universe screen').resolve()))
from verify import read,check,facets
from causal import seed,dirty_faces
from winding import lengths
from collections import Counter,defaultdict
C=it.combinations
def edge(a,b):return (min(a,b),max(a,b))
def seed0(t=4):
 K,T=seed(t)
 return K,{(x,y):1 if (y//5-x//5)%t==1 else -1 for x,y in T}
def sg(d,x,y):
 return d.get((x,y),0) if x<y else -d.get((y,x),0)
def verify(K,d,dirty=None):
 tag,h=check(K,set(d),dirty=dirty)
 if tag!='ok':return tag,h
 assert len({d[e]*h[e] for e in d})==1
 return tag,None
def tent(K,d,x,side):
 star={s for s in K if x in s}
 boundary=[tuple(i for i in s if i!=x) for s in star]
 faces=facets(boundary,3);cut=[f for f,(a,b) in faces.items() if side(a)!=side(b)]
 assert cut and not any(sg(d,x,v) for f in cut for v in f)
 assert not any(sg(d,u,v) for f in cut for u,v in C(f,2))
 y=1+max(max(s) for s in K)
 D=d.copy()
 future={v for s in boundary if side(s) for v in s}
 for v in future:
  l=sg(d,x,v)
  if l:
   del D[edge(x,v)]
   D[v,y]=-l
 D[x,y]=1
 new={tuple(sorted((*s,y if side(s) else x))) for s in boundary}|{tuple(sorted((*f,x,y))) for f in cut}
 return (K-star)|new,D
def store(file,K,d):
 with open(file,'x') as fp:
  for s in sorted(K):print(*s,*(sg(d,i,j) for i,j in C(s,2)),file=fp)
if __name__=='__main__':
 K,d=seed0();print(len(K),verify(K,d))
 for x in range(5):
  K,d=tent(K,d,x,lambda a:any(5<=i<10 for i in a) or any(i>=20 for i in a) and not any(i< x for i in a))
  print(x,len(K),verify(K,d))
