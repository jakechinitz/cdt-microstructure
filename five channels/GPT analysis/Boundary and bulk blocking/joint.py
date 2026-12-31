"""Independent seam test. Rebuild all triangles and wedge incidences before comparing."""
import sys, json
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
from fractions import Fraction as F
sys.dont_write_bytecode=True
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parents[2]/'CDT angular normalization 2026-12-12'))
from slab_classes import families
classes=defaultdict(Counter)
signatures={}
seam=None
for key,hs in families():
    for slab in hs:
        wedges=Counter()
        tris=set()
        for s in slab:
            k=sum(v<6 for v in s)
            for t in combinations(sorted(s),3):
                tris.add(t)
                j=sum(v<6 for v in t)
                if j in (0,3):
                    wedges['lower' if j else 'upper',k if j else 5-k]+=1
                else:
                    wedges['mixed',min((k,j),(5-k,3-j))]+=1
        lower=frozenset(t for t in tris if t[-1]<6)
        upper=frozenset(t for t in tris if t[0]>=6)
        q=wedges['lower',3]+wedges['upper',3]
        signature=(len(lower),len(upper),len(tris)-len(lower)-len(upper),
                   wedges['lower',4]+wedges['upper',4],len(slab),
                   tuple(sorted((k,n) for (side,k),n in wedges.items() if side=='mixed')))
        assert signatures.setdefault((key,q),signature)==signature
        if key[0]=='0':
            if seam is None: seam=lower
            assert lower==seam and len(lower)==10 and wedges['lower',4]==20
        classes[key,q][wedges['lower',3]]+=1

def polynomial(key,q):
    h=classes[key,q]
    assert set(h)<={5,6,7}
    return [F(h[m],sum(h.values())) for m in (5,6,7)]

def diff(key,q,key2,q2):
    return [x-y for x,y in zip(polynomial(key,q),polynomial(key2,q2))]
c=diff('01',12,'00',12)
assert c==[F(2,78),F(-1,78),F(-1,78)]
d=diff('00',10,'00',12)
assert d==[F(2,3),-F(1,3),-F(1,3)]
stored=json.loads((out/'seam.json').read_text(encoding='ascii'))
for row in stored['groups']:
    assert {int(k):n for k,n in row['lower_32'].items()}==classes[row['ends'],row['q']]
print("Verified all mixed and boundary wedge signatures within each of",len(classes),"classes.")
print("01 minus 00, Q=12, ascending powers of x:",*[str(z) for z in c])
print("00 at Q=10 minus Q=12:",*[str(z) for z in d])
print("Both differences have roots 1 and -2. Only 1 is positive.")
