"""Count active relationships and check the exchange operator on the vacuum."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Valley test'))
import numpy as np
from multi import Web
from itertools import product
from collections import Counter

def exchange():
    # One-copy basis, with a contiguous two-mode block per bond.
    for m in range(1,5):
        n=2**m
        X=np.zeros((n,n))
        for i in range(m):
            for j in range(n):
                X[j,j^(1<<i)]+=1
        v=np.ones(n)/np.sqrt(n)
        assert np.allclose(X@v,m*v)
        assert np.allclose((m*np.eye(n)-X)@v,0)
        assert np.allclose(X@v/m,v)
        print('incoming, exchange, full, mean',m,v@X@v,v@(m*np.eye(n)-X)@v,v@X@v/m)
def counts(cells,bounds):
    w=Web([(0,cells)],3.4,bounds=bounds)
    L=Counter(f for (_,f),j in w.out.items() if j is not None)
    assert max(map(len,w.pv.values()))<=4 and max(map(len,w.nb))<=4
    return np.array([L[i] for i in range(4)])
def audit():
    O,P,L,D,T=[(0,x,y,0) for x,y in [(0,0),(1,0),(0,1),(1,1),(2,0)]]
    box=[O,P,L,D,T,(0,2,1,0)]
    before=counts([O,P,L],box)
    for x,target in [(T,2),(D,3)]:
        diff=counts([O,P,L,x],box)-before
        print(x,'change in links',diff)
        assert diff.sum()==target
    box=[O,P]
    B=counts([],box)
    for k,l in [(1,0),(1,1),(1,2),(2,1),(2,2),(3,2),(2,3),(3,3)]:
        change=counts([O]*k+[P]*l,box)-B
        print(k,l,change)
        assert np.array_equal(change,[k+l,min(k,l),0,0])
def degree():
    for pairs in [[(0,1)],[(0,1),(1,2),(2,3),(3,0)]]:
        B=1+max(max(e) for e in pairs)
        z=2*len(pairs)/B
        for c in (1,2):
            count=lambda x:c*sum(x)+sum(min(x[i],x[j]) for i,j in pairs)
            for a in product(range(6),repeat=B):
                d=0
                for i,k in enumerate(a):
                    for s in [-1,1]:
                        if s<0 and k==0: continue
                        b=list(a);b[i]+=s
                        d+=(k+(s>0))*abs(count(b)-count(a))
                expect=(2*c+z)*(sum(a)+B/2)-sum(max(1,abs(a[i]-a[j])) for i,j in pairs)
                assert d==expect
if __name__=='__main__':
    exchange();degree();audit()
