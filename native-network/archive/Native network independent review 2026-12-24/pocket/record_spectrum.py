"""Q.11 support test. Exact integer multiplicities, high precision normalized probabilities."""
from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations
from math import log2, sqrt
assert __debug__
eta=D("0.0298668443935")
sets=list(combinations(range(-3,4),4))
def score(s):
    return sum(a*b for a,b in combinations(s,2))
# K^2=48-(2/3)*score. Three copies per unordered set.
mult=Counter(score(s) for s in sets)
def spectrum(n):
    p=[1]
    for i in range(n):
        nxt=[0]*(len(p)+24)
        for k,v in mult.items():
            for j,m in enumerate(p):
                nxt[j+k+13]+=m*3*v
        p=nxt
    assert sum(p)==105**n
    return p
def weights(a):
    return {s:(a*score(s)).exp() for s in sets}
def support_test(n,m,precision):
    with localcontext() as ctx:
        ctx.prec=precision
        a=2*eta/3
        Z=3*sum(weights(a).values())
        x=a.exp()
        power=x**(-13*m)/Z**m
        distribution=[]
        for j,d in enumerate(spectrum(m)):
            if d:distribution.append((j-13*m,d,power))
            power*=x
        assert abs(sum(num*p for k,num,p in distribution)-1)<D(10)**(-precision+6)
        largest=105**n
        mass=D(0)
        for k,num,p in reversed(distribution):
            take=min(largest,num)
            mass+=take*p
            largest-=take
            if largest==0:break
        assert not largest
        purity=sum(D(3)*(w/Z)**2 for w in weights(a).values())
        simple=(D(105)**n * purity**m).sqrt()
        assert mass<=simple
        return k,mass,mass.sqrt(),simple

def shared():
    a=2*eta/3
    W=weights(a)
    P={s:w/sum(W.values()) for s,w in W.items()}
    u={m:sum(p for s,p in P.items() if m in s) for m in range(-3,4)}
    print("Q.11 iid sets, probability central set includes 0, none of four neighbors has 0:",u[0]*(1-u[0])**4)
    print("Port letters and upper bound on agreement via one shared qubit:",{m:round(float(z/4),7) for m,z in u.items()},float(max(u.values())/2))
    # Alternative hard classical shared labels, marginal consistency only.
    from geometry import pocket
    missing=[next(b for b in range(5,10) if all((e[0],e[2])!=(i,b) for e in pocket())) for i in range(5)]
    colors={(i,b):(missing.index(b)-i)%5 for i,_,b,_,_ in pocket()}
    for j in range(5):
        assert {x for (i,b),x in colors.items() if i==j}=={1,2,3,4}
        assert {x for (i,b),x in colors.items() if b==j+5}=={1,2,3,4}
    for s in P:
        # Probability of this s and each fixed permutation given a fresh seam with the correct law.
        for letter in s:
            assert abs(u[letter]/4*(P[s]/u[letter])/6-P[s]/24)<D("1e-25")
    print("Alternative shared-label construction checked, color of cut",colors[0,5])
def smallcheck():
    # Equality case of the rank inequality for sorted spectra. Small independent enumeration.
    from itertools import product
    import numpy as np
    spectrum0=np.array([.70,.30])
    for n,m in [(1,2),(2,3),(2,4)]:
        r=2**n
        small=np.sort(np.array([np.prod(z) for z in product(spectrum0,repeat=n)]))[::-1]
        big=np.sort(np.array([np.prod(z) for z in product(spectrum0,repeat=m)]))[::-1]
        w=np.sum(big[:r])
        assert np.sum(np.sqrt(small*big[:r]))<=sqrt(w)+1e-14
        for shift in range(len(big)):
            assert np.sum(np.roll(big,shift)[:r])<=w+1e-14
    print("Small-spectrum controls passed.")
def histories():
    # One settled layer per entry. Compare equal-duration, equal-event paths.
    paths=[(0,1,2,1,0,0),(0,1,1,1,1,0),(0,0,0,0,0,0)]
    counts=[tuple(64+5*k for k in path) for path in paths]
    print("Owner-event sequences",counts,"totals",list(map(sum,counts)))
    assert sum(counts[0])==sum(counts[1])==404 and sum(counts[2])==384
    # H.14 illustrative swap schedule, independent single-cell registers only.
    W=weights(2*eta/3)
    purity=sum((w/sum(W.values()))**2 for w in W.values())/48
    print("One local SWAP surplus purity",purity,"five independent copies",purity**5)
if __name__=='__main__':
    print("Bits log2 dimensions per addition: raw, residual, event labels",10*log2(1680),10*log2(105),5*log2(1680))
    print("Extra rank needed if each C.8 owner event has only 1680 dimensions",105**2/1680,"factor per pair")
    print("score multiplicities per unordered set",sorted(mult.items()))
    for n,m in [(128,138),(138,148),(128,148),(0,10)]:
        k,mass,root,simple=support_test(n,m,52)
        k2,v,_,_=support_test(n,m,35)
        assert k==k2 and abs(v/mass-1)<D("1e-27")
        print(n,m,'cut score',k,'max false small %.10e, visibility <= %.10e, purity check %.10e'%(mass,root,simple))
    histories()
    smallcheck()
    shared()
