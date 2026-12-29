from conditional import *
from causal import seed,edge
from collections import Counter
from itertools import product
from math import log,acos,pi
base,T=seed(10)
local={s for s in base if max(s)<10}
outside=base-local
assert len(local)==20 and len(base)==200
E=lambda Q:{e for s in Q for e in C(s,2)}
old=E(base)
A={e:0 if e not in T else (-1 if e[1]//5-e[0]//5==9 else 1) for e in old}
def twoto4(Q):
    P=defaultdict(list)
    for c in Q:
        for w in C(c,4):P[w].append(c)
    pairs=E(Q|outside)
    for w,pair in P.items():
        if len(pair)!=2:continue
        new=tuple(sorted(set().union(*pair)-set(w)))
        if new in pairs:continue
        yield (Q-set(pair))|{tuple(sorted(new+t)) for t in C(w,3)}
def children():
    for k in (2,3,4,5):
        for F in sorted({t for q in local for t in C(q,k)}):
            if any(set(F)<=set(s) for s in outside):continue
            cells={s for s in local if set(F)<=set(s)}
            if (k-1)*len(cells)!=4:continue
            child=(local-cells)|{tuple(sorted((set(s)-{x})|{50})) for x in F for s in cells}
            yield 'stellar'+str(k),child
    for q in twoto4(local):
        for r in twoto4(q):yield 'two_flips',r
def shells(Q):
    P=set(w for s in Q for w in C(s,4))
    return set(allshell(P))-Q
def legal(Q):
    edges=E(Q)
    unknown=sorted(edges-old);assert len(unknown)<=6
    fixed={e:A[e] for e in edges&old}
    # Generate all 3^k assignments and prune by the oriented simplex catalogue.
    for labels in product([0,-1,1],repeat=len(unknown)):
        L=dict(fixed);L.update(zip(unknown,labels))
        ok=True
        for s in Q-base:
            if tuple(L[e] for e in C(s,2)) not in pat:ok=False;break
        if not ok:continue
        T={e for e,v in L.items() if v}
        tag,sg=check(Q,T)
        if tag!='ok' or len({L[e]*sg[e] for e in T})!=1:continue
        yield L
def necks(missing,L):
    return {F for F in missing if all(not L[x] for x in C(F,2))}
def lnw(K):
    return math.fsum(log(2)*(1-n*acos(.25)/(2*pi)) for n in Counter(t for s in K for t in C(s,3)).values())
def verify_period(Q):
    graph=E(Q)
    for i,j in graph:
        ti,tj=(i//5 if i<50 else 0),(j//5 if j<50 else 0)
        assert abs(tj-ti) in (0,1,9)
    # A vertical unaltered column still realizes the original ten-tick cycle.
    assert any(all(edge(5*t+a,5*((t+1)%10)+a) in graph for t in range(10)) for a in range(5))
def run():
    assert check(base,T)[0]=='ok'
    oldnecks=necks(shells(base),A);assert len(oldnecks)==10
    topo={};ways=Counter()
    for name,r in children():
        key=tuple(sorted(r));topo[key]=name;ways[key]+=1
    print('unique topologies',Counter(topo.values()),'raw',sum(ways.values()),flush=True)
    rows=[];ref=None
    for k,q in enumerate(sorted(topo)):
        K=outside|set(q);assert len(K)==204
        missing=shells(K)
        for L in legal(K):
            verify_period(K);n=len(set().union(*K));w=lnw(K)
            if ref is None:ref=w-(n-50)*log(4)
            assert abs(w-ref-(n-50)*log(4))<1e-10
            cuts=necks(missing,L)
            rows.append(dict(kind=topo[q],index=k,ways=ways[q],points=n,added=len(cuts-oldnecks),lost=len(oldnecks-cuts),factor=4**(n-50),angular=w,newedges=str({e:L[e] for e in sorted(set(L)-old)}),removed=str(sorted(old-set(L))),newnecks=str(sorted(cuts-oldnecks)),slab=str(q)))
    print('fillings',Counter((r['kind'],r['points'],r['added'],r['lost'],r['factor']) for r in rows))
    save('slab_count.csv',rows)
if __name__=='__main__':run()
