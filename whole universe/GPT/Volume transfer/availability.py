# A pure two-to-three spatial move requires identical past/future apex pairs.
# Count candidates on each input. Do not mutate or score these moves.
from results import *
def catalog(n):
    stem=n+'_trace_0';K,E,L,ws,B,N=verify(stem)
    data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
    p=phase(data);sides=defaultdict(dict);spedges=defaultdict(list);tri=defaultdict(list);stars=Counter()
    for q,k in zip(data,p):
        v=q[:5]
        stars.update(C(sorted(v),2))
        for u in v:
            F=tuple(sorted(set(v)-{u}))
            if F not in ws:continue
            ss={E[u,z] if u<z else -E[z,u] for z in F}
            if len(ss)==1 and 0 not in ss:sides[F][ss.pop()]=(u,int(k))
    for t in ws:
        for f in C(t,3):tri[f].append(t)
        for e in C(t,2):spedges[e].append(t)
    def clean(group):
        a=sides[group[0]]
        return len(a)==2 and all(sides[t]==a for t in group)
    A=Counter();R=Counter()
    for f,g in tri.items():
        assert len(g)==2
        if not clean(g):continue
        xy=tuple(sorted((set(g[0])|set(g[1]))-set(f)))
        if xy not in E:A[sides[g[0]][-1][1]]+=1
    F3={t for v in K for t in C(sorted(v),3)}
    for e,g in spedges.items():
        if len(g)!=3 or stars[e]!=6 or not clean(g):continue
        f=tuple(sorted(set().union(*g)-set(e)))
        if len(f)==3 and f not in F3:R[sides[g[0]][-1][1]]+=1
    return dict(start=n,total=len(ws),pure=sum(len(sides[t])==2 for t in ws),expand=sum(A.values()),shrink=sum(R.values()),disjointTimes=sum(a*r for u,a in A.items() for v,r in R.items() if (u-v)%10 not in (0,1,9)))
if __name__=='__main__':
    x=[catalog(n) for n in names];print(x);save('availability.csv',x)
