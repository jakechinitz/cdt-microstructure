"""Finite checks for the counting identities and two parallel births. No history sampling."""
from birth import *
from math import comb
def counts(maximum):
    # Enumerate only chains that cross the front. Their first vertex has
    # one or more -1 entries, with no component smaller than -1.
    extra=Counter();skips=Counter();cross=Counter()
    for u in product(range(-1,maximum+3),repeat=3):
        if min(u)!=-1 or sum(u)>maximum:continue
        j=sum(u)
        chain=list(prisms(u+(0,)))
        extra[j]+=len(chain)-24
        for z in range(0,maximum-j+1):
            steps=Counter(sum(f[-1])-sum(f[0]) for f in prisms(u+(z,)))
            skips[j+z]+=steps[5]
    # Independent cut count directly from the delayed primitive links
    for x in product(range(maximum+1),repeat=3):
        for j in range(1,maximum+1):
            v=x+(j,)
            for i in range(3):
                if x[i]:continue
                a=list(v);a[i]-=1
                tp=sum(lift(v))
                assert tp-sum(lift(tuple(a)))==2
                if tp-1<=maximum:cross[tp-1]+=1
    rows=[]
    for t in range(-3,maximum+1):
        choose=lambda n,k:comb(n,k) if n>=k else 0
        assert extra[t]==6*sum((4-r)*choose(t+r+1,1) for r in (1,2,3))
        assert skips[t]==24*sum(choose(t+r+2,2) for r in (1,2,3))
        assert cross[t]==3*choose(t+1,2)
        rows.append((t,extra[t],skips[t],cross[t]))
    return rows
def chain2(x,d):
    # Two sheet levels at old j=0,1, tangential thresholds 0,d.
    # The third slab above both thresholds exposes the obstruction.
    for p in permutations(range(4)):
        s=[x]
        for k in p:s.append(e(s[-1],k))
        ranks=[sum(z)+int(min(z[:3])>=0)+int(min(z[:3])>=d) for z in s]
        yield tuple(b-a for a,b in zip(ranks,ranks[1:]))
def two(d):
    c=Counter()
    for u in product(range(-1,4),repeat=3):
        for gaps in chain2(u+(2,),d):
            c[''.join(map(str,gaps))]+=1
    return c
if __name__=='__main__':
    print('start tick, surplus pieces, pieces skipping a tick, extra in-flight signals across cut')
    for row in counts(8):print(row)
    for d in [0,1,2]:
        print('offset',d,two(d))
