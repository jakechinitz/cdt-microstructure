import collections,itertools
from closed import Web
w=Web(4,40);u0=w.ids[(0,0,0,8)]
for j in range(4): w.birth(u0,j,'up')
t=w.ticks();out=collections.defaultdict(set)
for v,f in w.P:
    for i in range(4):
        if t[v[i+1]]-t[v[i]]==1: out[v[i]].add(v[i+1])
from functools import lru_cache
@lru_cache(None)
def ok(a,b): return a==b or (t[b]>t[a] and any(ok(x,b) for x in out[a]))
E={(v[i],v[k]) for v,f in w.P for i in range(5) for k in range(i+1,5)}
bad=[(a,b) for a,b in E if not ok(a,b)]
print('no path by first tick',sorted(collections.Counter(t[a] for a,b in bad).items()))
print('birth event tick',t[u0],' by ticks spanned',sorted(collections.Counter(t[b]-t[a] for a,b in bad if t[a]<30).items()))
steps={(v[i],v[i+1]) for v,f in w.P for i in range(4)}
print('of these early ones single links',sum((a,b) in steps for a,b in bad if t[a]<30),' total early',sum(t[a]<30 for a,b in bad))
