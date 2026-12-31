"""Read-only marked slab check. Prints JSON. No Monte Carlo results used."""
from collections import Counter, defaultdict
from itertools import combinations
from fractions import Fraction
from pathlib import Path
import sys, json, math
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent.parents[2] / "CDT angular normalization 2026-12-12"))
from slab_classes import families
import numpy as np

def angle(k,r):
    # Hinge on vertices 0,1,2. k vertices on the lower boundary.
    t = np.arange(5) >= k
    d2 = np.where(t[:,None]==t[None,:],1.,(1+3*r*r)/4)
    np.fill_diagonal(d2,0)
    g = (d2[1:,0,None]+d2[None,0,1:]-d2[1:,1:])/2
    assert np.linalg.eigvalsh(g).min()>0
    a = np.vstack((-np.ones(4),np.eye(4)))
    m = a @ np.linalg.inv(g) @ a.T
    return math.acos(-m[3,4]/math.sqrt(m[3,3]*m[4,4]))

groups=defaultdict(Counter)
fixed={}
checked=0
for key, slabs in families():
    for slab in slabs:
        faces=Counter(f for s in slab for f in combinations(sorted(s),4))
        assert set(faces.values())=={1,2}
        ends=[tuple(sorted(f for f,n in faces.items() if n==1 and all(v//6==j for v in f))) for j in (0,1)]
        assert sum(map(len,ends))==sum(n==1 for n in faces.values())
        k=Counter(sum(v<6 for v in s) for s in slab)
        assert k[4]==len(ends[0]) and k[1]==len(ends[1]) and set(k)<={1,2,3,4}
        for j,end in enumerate(ends):
            assert fixed.setdefault((key[j],j),end)==end
            tri=Counter(h for f in end for h in combinations(f,3))
            assert set(tri.values())=={2}
            if j==0:
                lower=len(tri)
                cut=set(combinations(end[0],3))
                assert len(cut)==4 and cut<=tri.keys()
                assert len(set(end)-{end[0]})>0
        # The marked four-channel cut has the known tensor insertion, no extra replicas.
        assert Fraction(1,2)**len(cut)==Fraction(1,16)
        p,q=k[4]+k[1],k[3]+k[2]
        groups[(key,p,q,lower,k[4])][k[3]]+=1
        checked+=1

def moments(hist):
    n=sum(hist.values())
    mean=Fraction(sum(m*w for m,w in hist.items()),n)
    return mean,sum(w*(m-mean)**2 for m,w in hist.items())/n

report=dict(checked=checked,fixed_insert="1/16",groups=[],angles={})
for r in (1,3,5):
    a,b=angle(4,r),angle(3,r)
    if r==1:
        assert all(math.isclose(z,math.acos(1/4)) for z in (a,b))
    report["angles"][r]=[a,b]
for (key,p,q,lower,k4),hist in sorted(groups.items()):
    mean,var=moments(hist)
    row=dict(ends=key,p=p,q=q,lower_triangles=lower,lower_41=k4,lower_32=dict(sorted(hist.items())),
             mean=str(mean),var=str(var),turn={})
    for r,(a,b) in report["angles"].items():
        row["turn"][r]=dict(mean=lower*math.pi-4*k4*a-float(mean)*b,variance=float(var)*b*b)
    report["groups"].append(row)
print(json.dumps(report,indent=2))
