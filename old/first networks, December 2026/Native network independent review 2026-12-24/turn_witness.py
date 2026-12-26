"""Oriented crossing count for the 3-fold defect from a lone net4 turn."""
from odd_homology import circuits,flat_raw,moves,rankp
from collections import Counter
f=flat_raw()
flat=circuits(f)
# Original relation contours form a list of signed edge chains, both orientations.
# Inspect at each bond, then explicitly decompose the long circuits into old relations.
for k,v in moves(f):
    if k!='turn': continue
    ix=next(i for i,w in enumerate(v) if w!=f[i])
    old=[z for z in flat if z[ix]==1]
    assert len(old)==6 and all(z[ix] in (-1,0,1) for z in flat)
    current=circuits(v)
    assert all(z[ix]%3==0 for z in current)
    assert all(z in flat for z in current if z[ix]==0)
    groups=[]
    from itertools import combinations
    for z in current:
        if z[ix]<=0:continue
        assert z[ix]==3
        def combine(g):
            c=Counter()
            for j in g:c.update(old[j])
            return c
        good=[g for g in combinations(range(6),3) if combine(g)==z]
        assert len(good)==1
        groups.extend(good)
    assert sorted(groups[0]+groups[1])==list(range(6))
    # Crossing functional kills all new boundaries modulo three but detects an old one.
    assert rankp(current+[old[0]],3)==rankp(current,3)+1
    print(ix,v[ix]%12,'six A-to-B contours become two triples',groups)
