"""Marked finite families only. No simulation or imports from the live estimates."""
from pathlib import Path
from collections import Counter
from fractions import Fraction
from itertools import combinations
import sys, json, math
sys.dont_write_bytecode=True
out=Path(__file__).resolve().parent
research=out.parents[2]
sys.path.insert(0,str(research/'CDT angular normalization 2026-12-12'))
from slab_classes import families
counts={}
example={}
bound={}
for key,hs in families():
    counts[key]=Counter()
    for h in hs:
        faces=Counter(f for s in h for f in combinations(sorted(s),4))
        assert set(faces.values())=={1,2}
        ends=[tuple(sorted(tuple(v%6 for v in f) for f,n in faces.items() if n==1 and all(v//6==j for v in f))) for j in (0,1)]
        for k,e in zip(key,ends):
            assert bound.setdefault(k,e)==e
            assert len(e)==5+3*int(k)
        assert sum(map(len,ends))==sum(n==1 for n in faces.values())
        assert {v for s in h for v in s}=={6*j+v for j in (0,1) for f in ends[j] for v in f}
        P=sum(sum(v<6 for v in s) in (1,4) for s in h)
        Q=len(h)-P
        assert P==sum(map(len,ends)) and Q in [10,12]
        counts[key][Q]+=1
        if Q==12:example[key]=h
def cycle(word):
    keys=[word[i]+word[(i+1)%4] for i in range(4)]
    ways=math.prod(counts[k][12] for k in keys)
    # Construct one example per cycle, checking the seam as well as the count identity.
    h=[tuple(sorted(((i+v//6)%4,v%6) for v in s)) for i,k in enumerate(keys) for s in example[k]]
    assert len(h)==len(set(h))
    assert set(Counter(f for s in h for f in combinations(s,4)).values())=={2}
    n0=len({v for s in h for v in s})
    n41=sum(1 in Counter(t for t,v in s).values() for s in h)
    tri={f for s in h for f in combinations(s,3)}
    sl=sum(len({t for t,_ in f})==1 for f in tri)
    tl=len(tri)-sl
    assert (n0,n41,len(h)-n41,sl,tl)==(22,52,48,52,192)
    return dict(ways=ways,N0=n0,N41=n41,N32=len(h)-n41,spatial=sl,mixed=tl)
a,b=cycle('0101'),cycle('0011')
q=Fraction(a['ways'],b['ways'])
assert q==Fraction(676,675)
res=dict(checked=sum(sum(v.values()) for v in counts.values()),marked_counts=counts,
         alternating=a,grouped=b,alternating_to_grouped=str(q),effective_action_difference=-math.log(q))
print(res)
with (out/'marked_result.json').open('x') as f:json.dump(res,f,indent=2)
