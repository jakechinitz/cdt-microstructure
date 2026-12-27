import collections as co,itertools as it
from itertools import combinations as C
def key(K,arcs):
    T={tuple(sorted(t)) for t in arcs}
    # All ordered root simplices with least incidence signature are tried.
    # A map of one ordered simplex forces the map across each glued facet.
    neigh=co.defaultdict(list);deg=co.Counter();tn=co.Counter();root={}
    for e in T:tn.update(e)
    for s in K:
        deg.update(s)
        for j in range(5):neigh[s[:j]+s[j+1:]].append(s[j])
    assert all(len(x)==2 and x[0]!=x[1] for x in neigh.values())
    V={i:(deg[i],tn[i]) for i in deg}
    ec=co.Counter(e for s in K for e in C(s,2))
    nbr=co.defaultdict(list)
    for (i,j),n in ec.items():
        nbr[i].append((j,n,(i,j) in T));nbr[j].append((i,n,(i,j) in T))
    for _ in range(5):
        col={i:(V[i],tuple(sorted((n,t,V[j]) for j,n,t in nbr[i]))) for i in V}
        ranks={v:k for k,v in enumerate(sorted(set(col.values())))}
        V={i:ranks[v] for i,v in col.items()}
    def identify(s):
        return {i:(V[i],tuple(sorted((V[j],ec[min(i,j),max(i,j)],(min(i,j),max(i,j)) in T) for j in s if j!=i))) for i in s}
    for s in K:root[s]=tuple(sorted(identify(s).values()))
    sig=min(root.values())
    best=None;aut=0
    for s,ss in root.items():
        if sig!=ss:continue
        local=identify(s)
        for p in it.permutations(s):
            if tuple(local[i] for i in p)!=sig:continue
            d=dict(zip(p,range(5)));q=[p];visited={s};word=[]
            for a in q:
                for i,x in enumerate(a):
                    f=a[:i]+a[i+1:]
                    u,v=neigh[tuple(sorted(f))]
                    y=v if x==u else u
                    word.append(d.setdefault(y,len(d)))
                    b=f+(y,);z=tuple(sorted(b))
                    if z not in visited:q.append(b);visited.add(z)
            assert len(q)==len(K)
            code=(tuple(word),tuple(sorted((d[i],d[j]) for i,j in arcs)))
            if best is None or code<best:best=code;aut=1
            elif code==best:aut+=1
    return best,aut
def facets(K,k):
    r=co.defaultdict(list)
    for s in sorted(K):
        for f in C(s,k):r[f].append(s)
    return r
