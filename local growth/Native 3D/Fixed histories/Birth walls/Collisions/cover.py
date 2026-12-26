"""Independent event-cover count on the closed UP histories."""
from clocks import *
from itertools import combinations
from functools import lru_cache
def covers(w,lo,hi):
    t=w.ticks()
    p=defaultdict(set);E=defaultdict(set);labels=defaultdict(set)
    for v,f in w.P:
        for a,b in combinations(range(5),2):p[v[a],v[b]].add(b-a)
        for i,(a,b) in enumerate(zip(v,v[1:])):
            E[a].add(b);labels[a,b].add(f[i])
    out=defaultdict(set);into=defaultdict(set)
    # Check transitive reduction by dynamic programming in each local time interval.
    @lru_cache(None)
    def seq(x,y):
        if x==y:return ()
        if t[x]>=t[y]:return None
        for z in E[x]:
            r=seq(z,y)
            if r is not None:return (z,)+r
        return None
    for a in list(E):
        for b in E[a]:
            if not any(z!=b and seq(z,b)!=None for z in E[a]):
                out[a].add(b);into[b].add(a)
    seq.cache_clear()
    @lru_cache(None)
    def paths(a,b):
        if a==b:return {(0,0,0,0)}
        if t[a]>=t[b]:return set()
        vals=set()
        for x in out[a]:
            for d in paths(x,b):
                for i in labels[a,x]:vals.add(d[:i]+(d[i]+1,)+d[i+1:])
        return vals
    audit=Counter();bad=Counter();first={}
    for a,b in p:
        if not lo<=t[a]<=t[b]<=hi:continue
        if t[b]-t[a]==1 and b in out[a]:continue
        r=paths(a,b)
        assert r
        if len(r)>1:
            bad[len(r)]+=1
            first.setdefault('mult',str((a,b,r)))
        if max(map(sum,r))<t[b]-t[a]:audit['no_unit_path']+=1
        if max(map(sum,r))>4:
            audit['path_gt_4']+=1
            first.setdefault('long',str((a,b,t[a],t[b],r,p[a,b])))
        if len(p[a,b])>1:audit['multiple_ranks']+=1
    paths.cache_clear()
    region=[v for v in t if lo<=t[v]<=hi]
    c=Counter((len(into[a]),len(out[a])) for a in region)
    k=Counter(tuple(sorted(i for b in out[a] for i in labels[a,b])) for a in region)
    delay=Counter(t[b]-t[a] for a in region for b in out[a])
    return dict(pieces=len(w.P),unread=len(w.lost),full_out=str(Counter(len(E[a]) for a in region)),cover=str(c),axis=str(k),ticks=dict(delay),mult=dict(bad),audit=dict(audit),first=first)
def web(n,T,spots):
    w=Web(n,T)
    for spot in spots:
        for k in range(4):w.birth(w.ids[spot],k)
    return w
if __name__=='__main__':
    o=(0,0,0,8)
    for n,T,add in [(4,32,[]),(5,34,[]),(4,36,[(1,0,0,9)]),(4,36,[(2,2,0,8)]),(4,36,[o])]:
        print(n,T,add,json.dumps(covers(web(n,T,[o]+add),5,T-6)),flush=True)
