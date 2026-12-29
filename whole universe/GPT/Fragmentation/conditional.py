from segment import *
import itertools
sys.path.insert(0,'../Simplex without slices')
from causal import check
# All oriented complete bipartite time components, possibly with neutral vertices.
pat=set()
for sides in itertools.product((-1,0,1),repeat=5):
    if 1 in sides and -1 in sides:
        pat.add(tuple(sides[j] if sides[i]*sides[j]<0 else 0 for i,j in C(range(5),2)))
assert len(pat)==180
@lru_cache(None)
def options(fixed):
    return [t for t in pat if all(x==2 or x==v for x,v in zip(fixed,t))]
def fill(K,L,F):
    edges=list(C(F,2));idx={e:i for i,e in enumerate(edges)}
    tests=set()
    for p in K:
        if len(set(p)&set(F))<2:continue
        ee=list(C(p,2))
        fixed=tuple(2 if e in idx else L[e] for e in ee)
        pos=[i for i,e in enumerate(ee) if e in idx]
        a=tuple(idx[ee[i]] for i in pos)
        poss=tuple(sorted(set(tuple(t[i] for i in pos) for t in options(fixed))))
        assert poss;tests.add((a,poss))
    left={(None,)*10}
    for a,poss in sorted(tests,key=lambda t:(len(t[1]),-len(t[0]))):
        nxt=set()
        for prev in left:
            for sig in poss:
                if all(prev[i] is None or prev[i]==v for i,v in zip(a,sig)):
                    u=list(prev)
                    for i,v in zip(a,sig):u[i]=v
                    nxt.add(tuple(u))
        left=nxt
    assert tuple(L[e] for e in edges) in left
    allowed=[]
    for t in sorted(left):
        assert None not in t
        alt=L.copy();alt.update(zip(edges,t))
        if all(t[i]==L[e] for i,e in enumerate(edges)):
            allowed.append(t);continue
        T={e for e,v in alt.items() if v}
        tag,sg=check(K,T)
        if tag=='ok' and len({alt[e]*sg[e] for e in T})==1:allowed.append(t)
    return len(left),allowed
def allshell(W):
    ext=defaultdict(list)
    for w in W:ext[w[:3]].append(w[-1])
    return sorted(t+(a,b) for t,v in ext.items() for a,b in C(sorted(v),2) if all(w in W for w in C(t+(a,b),4)))
def solve(stem):
    K,W,L,sp=mesh(Path(stem+'.txt'));S=allshell(W)
    assert not set(K)-set(S)
    candidates=sorted(set(S)-set(K));print(stem,len(candidates),flush=True)
    rows=[]
    for F in candidates:
        n,allowed=fill(K,L,F)
        e=list(C(F,2));changes=Counter()
        nearby=[q for q in candidates if len(set(F)&set(q))>=2]
        for t in allowed:
            alt=L.copy();alt.update(zip(e,t))
            local=sum(not any(alt[u] for u in C(q,2)) for q in nearby)
            changes[local]+=1
        yes=int((0,)*10 in allowed)
        rows.append(dict(stem=stem,shell=' '.join(map(str,F)),initial=int(not any(L[u] for u in e)),candidate=n,yes=yes,no=len(allowed)-yes,local_distribution=str(dict(sorted(changes.items()))),patterns=' '.join(''.join('0+-'[s] for s in u) for u in allowed)))
    print(Counter((r['yes'],r['no']) for r in rows),flush=True)
    return rows
if __name__=='__main__':
    save('conditional.csv',sum((solve(s) for s in ['a1_thin_3650','a1_spread_5250']),[]))
