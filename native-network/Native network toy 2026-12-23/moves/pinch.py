# Does each cell keep ten distinct points after pasting? Separate check of the review's claim.
import sys
fn=sys.argv[1];sys.argv=['paste.py',fn,'4']
import paste,verify
from verify import PERM,M
from collections import Counter
def pinch(s):
    n=len(s)//4;f=list(range(20*n))
    def fnd(x):
        while f[x]!=x: f[x]=f[f[x]];x=f[x]
        return x
    for (a,r),(b,g) in s.items():
        G=PERM[g];q=G[r]
        for i in range(4):
            if i!=r: f[fnd(10*a+i)]=fnd(10*(n+b)+M[q][G[i]]);f[fnd(10*a+M[r][i])]=fnd(10*(n+b)+G[i])
    bad=[c for c in range(2*n) if len({fnd(10*c+k) for k in range(10)})<10]
    hexbad=0
    for c in range(2*n):
        for r in range(4):
            v=[fnd(10*c+i) for i in range(4) if i!=r]+[fnd(10*c+M[r][i]) for i in range(4) if i!=r]
            hexbad+=len(set(v))<6
    return len(bad),hexbad//2
paste.analyse=lambda s:pinch(s)
C={}
for l in open(fn):
    if l.startswith('FILL'):
        k0,k1,r=paste.run(l,4);C.setdefault((k0,k1),Counter())['pinched' if r[0] else 'all cells keep ten points',(r[1]>0)]+=1
print(fn,{k:dict(v) for k,v in C.items()})
