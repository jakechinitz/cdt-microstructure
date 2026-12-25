"""Exact rational spin-sector checks in a rescaled occupation basis.
No floating threshold. The boundary has four spin-3/2 slots, in a common frame.
"""
from itertools import product
from math import comb,prod
import sympy as s
from collections import Counter
slot=list(product(range(4),repeat=4))
def swap(x,i,j):
    y=list(x);y[i],y[j]=y[j],y[i]
    return tuple(y)
def group(m):
    states=[x for x in slot if sum(x)==m]
    n=len(states)
    def perm(i,j):
        return s.Matrix([[int(swap(x,i,j)==y) for y in states] for x in states])
    def prob(x,y,i,j):
        if any(x[k]!=y[k] for k in range(4) if k!=i and k!=j):return 0
        return s.Rational(comb(3,y[i])*comb(3,y[j]),comb(6,y[i]+y[j]))
    def proj(i,j):
        A=s.Matrix([[prob(x,y,i,j) for y in states] for x in states])
        G=s.diag(*[prod(comb(3,a) for a in x) for x in states])
        assert A*A==A and G*A==A.T*G
        return A
    I=s.eye(n)
    X,Y=proj(0,1),proj(2,3)
    P=[X*Y,X+Y-2*X*Y,(I-X)*(I-Y)]
    W,Z=perm(1,3),perm(0,2);D=perm(0,1)*perm(2,3)
    Q=[W*A*W for A in P]
    assert all(Z*A*Z==B for A,B in zip(P,Q))
    assert sum(P,s.zeros(n))==sum(Q,s.zeros(n))==I
    return P,Q,D,W,Z
def run():
    data=[[0]*6 for _ in range(3)]
    matrix=[[0]*3 for _ in range(3)]
    for m in range(13):
        P,Q,D,W,Z=group(m)
        for j,(A,B) in enumerate(zip(P,Q)):
            assert A*D==D*A and B*D==D*B
            line=[A.trace(),(D*A).trace(),(D*B).trace(),(B*A).to_DM().rank(),(B*(W+Z)*A).to_DM().rank(),(B*A).trace()]
            for k,r in enumerate(line):data[j][k]+=r
            for k,C in enumerate(Q):matrix[j][k]+=(C*A).trace()
    print('dim,traces,overlap rank,symmetric route rank,trace(P1 P0)')
    for row in data:
        d,a,b,r,u,p=row
        assert r==d-abs(a-b)/2
        print(row)
    print('mean sector transitions, keeping slots fixed, no forced sector conservation')
    for (d,*_),v in zip(data,matrix):
        assert sum(v)==d
        print([z/d for z in v],[round(float(z/d),6) for z in v])
    assert [row[3] for row in data]==[28,105,81]
if __name__=='__main__':run()
