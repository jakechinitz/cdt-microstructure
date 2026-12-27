"""Recover a backward 2x2x2 stencil by boolean inversion. Independent samples separate."""
from single import *
from collections import Counter
import json
C=np.array([float(x['true']) for x in csv.DictReader(open('single.csv'))])
g=np.array([C[1],C[3]-C[1],C[15]-C[7],C[255]-C[127]])
coeff=C.copy()
for j in range(8):
    for m in range(256):
        if (m>>j)&1:coeff[m]-=coeff[m^(1<<j)]
# Translation-normalized interactions. All significant coefficients have
# a vertex in the support equal to its coordinatewise maximum.
def norm(m):
    S=np.array([p for i,p in enumerate(positions) if m>>i&1])
    return tuple(sorted(map(tuple,(S-S.max(0)).tolist())))
base={}
for m,c in enumerate(coeff):
    if not m:continue
    key=norm(m)
    if key in base:assert abs(base[key]-c)<1e-7
    base[key]=c
support={k:v for k,v in base.items() if abs(v)>1e-7}
def cost(S):
    S=set(S);return sum(v for p in S for k,v in support.items() if all(tuple(a+b for a,b in zip(p,q)) in S for q in k))
def isideal(m):
    return all(not(m>>i&1) or before(m,i)==len(prev[i]) for i in range(8))
if __name__=='__main__':
    print('previous table',g)
    ideals=[m for m in range(256) if isideal(m)]
    print(len(ideals),max(abs(C[m]-design[m]@g) for m in ideals))
    print('support',len(support),sum((0,0,0) not in k for k in support))
    print('max residual',max(abs(cost([p for i,p in enumerate(positions) if m>>i&1])-C[m]) for m in range(256)))
    chosen=[(m,i) for m in range(256) for i in range(8) if not(m>>i&1)]
    print('event table errors',sum(abs(C[m]-design[m]@g)>1e-7 for m in range(256)),max(abs(C-design@g)))
    print('unadjusted errors',sum(abs(C[m+(1<<i)]-C[m]-g[before(m,i)])>1e-7 for m,i in chosen))
    print('latest errors',sum(abs(C[m+128]-C[m]-g[before(m,7)])>1e-7 for m in range(128)))
    with open('stencil.json','x') as f:json.dump([[k,float(v)] for k,v in support.items()],f)
    with open('incoming.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['mask','j','charge','predicted','ideal_predecessors'])
        for m in range(128):
            j=before(m,7)
            w.writerow([m,j,C[m+128]-C[m],g[j],isideal(m)])
