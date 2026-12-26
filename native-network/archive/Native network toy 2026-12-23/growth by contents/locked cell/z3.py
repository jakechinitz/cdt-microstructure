import sys;sys.argv=['x'];sys.path[:0]=['/tmp/point','/tmp/patch','/tmp/exact']
from pt import *
import os,time
from collections import deque
V4={p for p in PERM if all(p[p[i]]==i for i in range(4))};c3=(0,2,3,1);c3b=comp(c3,c3)
def cl(p): return 0 if p in V4 else 1 if comp(p,inv(c3)) in V4 else 2
def allowed(s):
    n=len(s)//4;adj=[[] for _ in range(2*n)]
    for (a,r),(b,g) in s.items(): k=cl(PERM[g]);adj[a].append((n+b,k));adj[n+b].append((a,-k))
    h={0:0};Q=deque([0]);bad=0
    while Q:
        x=Q.popleft()
        for y,k in adj[x]:
            v=(h[x]+k)%3
            if y not in h: h[y]=v;Q.append(y)
            elif h[y]!=v: bad+=1
    return len(h)==2*n,bad//2
assert len(V4)==4 and all((cl(comp(a,b))-cl(a)-cl(b))%3==0 for a in PERM for b in PERM)
def tcount(s):
    P,t=points(s);return Counter(t[p] for p in set(P.values()))
for f in ('f3x3x3','p3x3x3','f2x3x3','p2x3x3'):
    s=load('/tmp/exact/'+f);print(f,'cells',len(s)//2,'connected %s, clashes with unequal edges %d'%allowed(s),'points by corner count',dict(sorted(tcount(s).items())))
