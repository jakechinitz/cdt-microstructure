"""Independent star matching counts and local readout bounds. No random draws."""
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import lru_cache
from math import factorial, exp, fsum, log2
from collections import Counter, defaultdict
from fractions import Fraction as F
assert __debug__
eta=.0298668443935
sets=list(combinations(range(-3,4),4))
K=lambda s:48-(sum(s)**2-sum(i*i for i in s))/3
w={s:exp(-eta*K(s)) for s in sets}
Z=fsum(w.values())
P={s:w[s]/Z for s in sets}
u={m:fsum(p for s,p in P.items() if m in s) for m in range(-3,4)}
p={m:v/4 for m,v in u.items()}

def mask(s,t):return sum(1<<j for j,m in enumerate(s) if m in t)
@lru_cache(None)
def sat(ms):
    # Distinct choices for each neighbor from its intersection with the center.
    def seek(i,used):
        if i==4:return True
        x=ms[i]&~used
        while x:
            j=x&-x;x-=j
            if seek(i+1,used|j):return True
        return False
    return seek(0,0)
def hall(ms):
    for subset in range(1,16):
        union=0
        for i,v in enumerate(ms):
            if subset>>i&1:union|=v
        if union.bit_count()<subset.bit_count():return False
    return True
def count():
    fails=[]
    for ms in combinations_with_replacement(range(1,16),4):
        ok=sat(ms)
        assert ok==hall(ms)
        if not ok:
            mult=24
            for k in Counter(ms).values():mult//=factorial(k)
            fails.append((*ms,mult))
    prob=[]
    for s in sets:
        q=defaultdict(float)
        for t in sets:q[mask(s,t)]+=P[t]
        assert abs(fsum(q.values())-1)<1e-13
        bad=fsum(k*q[a]*q[b]*q[c]*q[d] for a,b,c,d,k in fails)
        prob.append(bad)
    q=Counter(mask(sets[0],t) for t in sets)
    uniform=F(sum(k*q[a]*q[b]*q[c]*q[d] for a,b,c,d,k in fails),35**4)
    print("set-only star local failure, uniform",uniform,float(uniform))
    fail=fsum(P[s]*bad for s,bad in zip(sets,prob))
    print("set-only star local failure, Q.11",fail)
    for L in (4,6,8):
        # A sites at even triples have disjoint stars at any even period L.
        chosen=list(product(range(0,L,2),repeat=3))
        sites={(0,*x) for x in chosen}
        sites.update((1,*((x[k]+(p==k+1))%L for k in range(3))) for x in chosen for p in range(4))
        assert len(sites)==5*len(chosen)
        print("L, disjoint stars, bound on all sites matchable",L,len(chosen),(1-fail)**len(chosen))
    print("conditional range",min(prob),max(prob))
    print("single witness (zero in center, absent at all four neighbors)",u[0]*(1-u[0])**4)
    print("separately, fresh independent A labels causing a B collision",1-fsum(24*p[i]*p[j]*p[k]*p[l] for i,j,k,l in sets))
    print("local port law",p)
    print("seven-letter agreement ceiling with iid residuals",2*fsum(x*x for x in p.values()))
    print("residual entropy bits", -fsum(v*log2(v/3) for v in P.values()))
    print("35 set multiplicities",Counter(round(3*K(s)) for s in sets))
    # The unordered-set sectors are fixed in the encoding. In a 48-dimensional
    # sector the sharp port projectors have rank 12, including both orientations.
    for s in sets:
        for j in range(4):
            assert Counter(z[j] for z in permutations(s) for sign in [-1,1])=={m:12 for m in s}
    tr=F(12,8)
    maxsq=1+(tr-1)**2
    print("compressed trace, trace-square ceiling, correlated agreement ceiling",tr,maxsq,4*maxsq/6)
    # Maximal value by enumerating all extreme eigenvalue patterns.
    assert max(sum(z*z for z in v) for v in product((F(0),F(1,2),F(1)),repeat=6) if sum(v)==tr)==maxsq
    assert maxsq*4/6==F(5,6)
if __name__=="__main__":count()
