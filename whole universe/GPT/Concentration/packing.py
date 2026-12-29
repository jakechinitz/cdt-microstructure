from diagnose import *
from functools import lru_cache
from itertools import combinations
from metrics import save
def confirm(path,group,rows):
    K,ct,P,L,neck=scan(path)
    W={};adj=defaultdict(set)
    for r,j in zip(np.loadtxt(path,dtype=int),np.loadtxt(path.with_suffix('.wind'),dtype=int)):
        a=list(map(int,r[:5]));t=[0]+list(map(int,j))
        for i,k in C(range(5),2):
            x=a[i];y=a[k];d=t[k]-t[i]
            assert W.setdefault((x,y),d)==d and W.setdefault((y,x),-d)==-d
            adj[x].add(y);adj[y].add(x)
    # Independent enumeration, via five-cliques in the graph of spatial edges.
    def rec(a,S):
        if len(a)==5:
            if all(w in P for w in C(a,4)):yield a
            return
        for x in sorted(S):
            yield from rec(a+(x,),{y for y in S&adj[x] if y>x and not L[x,y]})
    full=sorted(rec((),set(ct)))
    assert full==sorted(f for f in neck if not any(L[e] for e in C(f,2)))
    # A potential on the complement proves all winding walks must touch F.
    good=[]
    for f in full:
        assert f not in K
        pool=set(ct)-set(f)
        v=min(pool);q=[v];u={v:0};ok=True
        for x in q:
            for y in adj[x]&pool:
                if y not in u:u[y]=u[x]+W[x,y];q.append(y)
                if u[y]!=u[x]+W[x,y]:ok=False
        if ok and len(q)==len(pool):good.append(f)
    if not good:
        return dict(mode=group,stem=path.stem,pieces=len(K),raw=len(full),proved=0,maximum=0,largest=0,chunks='')
    assert len(good)==len(full)
    # Verify orientations by the two lift copies of the boundary adjacent to the complement.
    for f in good:
        pool=set(ct)-set(f);v=min(pool);q=[v];u={v:0}
        for x in q:
            for y in adj[x]&pool:
                if y not in u:u[y]=u[x]+W[x,y];q.append(y)
        sides={}
        for w in C(f,4):
            for z in P[w]:
                arrows={L[x,z] for x in w}-{0}
                assert len(arrows)==1
                sign=next(iter(arrows))
                for x in w:
                    offset=u[z]+W[z,x]-(W[f[0],x] if x!=f[0] else 0)
                    assert sides.setdefault(sign,offset)==offset
        assert abs(sides[1]-sides[-1])==1
    m=len(good);conf=[sum(1<<j for j,g in enumerate(good) if not set(f).isdisjoint(g)) for f in good]
    @lru_cache(None)
    def best(mask):
        if not mask:return ()
        i=max((k for k in range(m) if mask>>k&1),key=lambda j:(mask&conf[j]).bit_count())
        yes=(i,)+best(mask&~conf[i])
        if mask&conf[i]==1<<i:return yes
        no=best(mask^(1<<i))
        return max(yes,no,key=len)
    # More efficient recursion by branching on the most frequent vertex.
    @lru_cache(None)
    def pack(mask):
        if not mask:return ()
        x=Counter(j for i,f in enumerate(good) if mask>>i&1 for j in f).most_common(1)[0][0]
        ids=[i for i,f in enumerate(good) if mask>>i&1 and x in f]
        res=max(((i,)+pack(mask&~conf[i]) for i in ids),key=len)
        if len(ids)>1:
            other=pack(mask^sum(1<<i for i in ids))
            res=max(res,other,key=len)
        return res
    choice=pack((1<<m)-1)
    assert len(choice)<=10
    F=[good[k] for k in choice]
    assert len(set().union(*map(set,F)))==len(F)*5
    omitted={w for f in F for w in C(f,4)}
    dual=defaultdict(set)
    for w,(a,b) in P.items():
        if w in omitted:continue
        x,y=(tuple(sorted(w+(z,))) for z in (a,b));dual[x].add(y);dual[y].add(x)
    comp={};sizes=[]
    for x in sorted(K):
        if x in comp:continue
        i=len(sizes);q=[x];comp[x]=i
        for y in q:
            for z in dual[y]:
                if z not in comp:comp[z]=i;q.append(z)
        sizes.append(len(q))
    assert len(sizes)==len(F)
    ring={}
    for f in F:
        sides={}
        for w in C(f,4):
            for z in P[w]:
                sign=next(iter({L[x,z] for x in w}-{0}))
                k=comp[tuple(sorted(w+(z,)))]
                assert sides.setdefault(sign,k)==k
        assert sides[-1] not in ring
        ring[sides[-1]]=sides[1]
        rows.append(dict(mode=group,stem=path.stem,vertices=' '.join(map(str,f)),source=sides[-1],target=sides[1],pieces=sizes[sides[1]]))
    j=0;order=[]
    for i in range(len(F)):
        assert j not in order;order.append(j);j=ring[j]
    assert j==0
    return dict(mode=group,stem=path.stem,pieces=len(K),raw=len(full),proved=m,maximum=len(F),largest=max(sizes),chunks=' '.join(str(sizes[i]) for i in order))
if __name__=='__main__':
    out=[];rows=[]
    for mode in ['turn','prior']:
        for r in [0,1]:
            for p in paths(16000,r):
                for m in ([0,8000,16000] if mode=='turn' else [8000,16000]):
                    path=Path(f'{p}_{m}.txt')
                    v=confirm(path if mode=='prior' else Path(path.name),mode,rows)
                    print(mode,v['stem'],v['raw'],v['maximum'],v['largest'],flush=True);out.append(v)
    save('maxima.csv',out);save('cuts_exact.csv',rows)
