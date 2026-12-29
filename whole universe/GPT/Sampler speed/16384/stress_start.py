"""Deterministic initial spatial stellar subdivisions. No Monte Carlo sweeps."""
import heapq,math,sys,itertools,collections,os,json,subprocess as sp
import numpy as np
from build import here,prev,save,sha,OFFSET
from run_large import decode
sys.path.insert(0,str(prev.parent.parent/'Main continuation'/'Stutter'))
import stutter
from scores import score
base=here/'stress_starts'
def make(k):
 p={20:9,30:8}[k]
 t=[i for i in range(k) for _ in range(2*p)]
 degree=[0]*len(t)
 simplices={}
 def add(a):
  key=tuple(sorted(a))
  assert len(set(a))==5 and key not in simplices
  simplices[key]=a
  for i in a:degree[i]+=1
 origin={}
 for j in range(k):
  for a,b in itertools.product(range(p),repeat=2):
   q=sorted([a,(a+1)%p,p+b,p+(b+1)%p])
   f=tuple(2*p*j+x for x in q)
   g=tuple(2*p*((j+1)%k)+x for x in q)
   for i in range(4):add(f[:i+1]+g[i:])
   origin[f]=(2*p*((j-1)%k)+q[0],g[3])
 # Integer apportionment. A flat central plateau and linear shoulders.
 middle=k//2
 weights=(1,2,3,4,4,4,3,2,1)
 count=(16380-len(simplices))//6
 allot=[w*count//sum(weights) for w in weights]
 for j in sorted(range(9),key=lambda i:-(weights[i]*count%sum(weights)))[:count-sum(allot)]:allot[j]+=1
 cuts=dict(zip(range(middle-4,middle+5),allot))
 heap={j:[[],[]] for j in cuts}
 def value(f,pair):
  return 4*sum(degree[x] for x in f)+3*sum(degree[x] for x in pair)
 def insert(f,pair):
  j=t[f[0]]
  high=(j-middle)%2==0 and (2*p*j+p//2) in f
  heapq.heappush(heap[j][int(high)],(value(f,pair),f,pair))
 for f,pair in origin.items():
  if t[f[0]] in cuts:insert(f,pair)
 for turn in range(max(allot)):
  for j,n in cuts.items():
   if turn>=n:continue
   focus=(j-middle)%2==0 and turn<min(n,110)
   options=heap[j][int(focus)]
   while True:
    old,f,pair=heapq.heappop(options)
    if value(f,pair)==old:break
    insert(f,pair)
   y=len(t);t.append(j);degree.append(0)
   assert t[pair[0]]==j-1 and t[pair[1]]==j+1 and all(t[x]==j for x in f)
   for tip in pair:
    a=simplices.pop(tuple(sorted(f+(tip,))))
    for x in a:degree[x]-=1
   for i in range(4):
    g=tuple(sorted(f[:i]+f[i+1:]+(y,)))
    for tip in pair:add(g+(tip,))
    insert(g,pair)
 assert len(simplices)==16380
 assert sum(degree)==5*len(simplices)
 text=[];wind=[]
 for a in simplices.values():
  times=[t[x] for x in a]
  lift=[int(x==0 and k-1 in times) for x in times]
  z=[x+k*w for x,w in zip(times,lift)]
  assert max(z)-min(z)==1
  text.append(' '.join(map(str,(*a,*[v-u for u,v in itertools.combinations(z,2)]))))
  wind.append(' '.join(str(u-lift[0]) for u in lift[1:]))
 profile=[max(v for i,v in enumerate(degree) if t[i]==j) for j in range(k)]
 return ('\n'.join(text)+'\n').encode(),('\n'.join(wind)+'\n').encode(),profile,cuts
def validate(raw,k):
 h,n,m,bins=decode(raw,k)
 assert h==0
 a=np.frombuffer(raw,dtype='<i4',count=25*m,offset=OFFSET).reshape(m,25)
 b=a[:,:15].astype(np.int64)
 assert len(np.unique(b[:,:5]))==n
 p,_,_=stutter.one(b,k)
 T,amp,rank,_=score(p)
 return dict(points=n,pieces=m,order=list(map(int,p)),volumes=list(bins),T=float(T),amp=float(amp),rank=float(rank),parity=float(abs(sum((-1)**i*x for i,x in enumerate(bins)))/m))
if __name__=='__main__':
 for k in (20,30):
  text,wind,p,cuts=make(k)
  print(k,p,score(p),cuts)
