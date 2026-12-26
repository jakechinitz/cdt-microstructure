"""Local signed-area rank checks. No Lorentzian channel spectrum is assumed."""
from patch_exact import *
r=-s.Rational(1,3)
g=s.eye(4)+r*s.ones(4)
def row(i,j,g):
    B=s.Matrix.hstack(s.Matrix(bits(i)),s.Matrix(bits(j)))
    H=B.T*g*B
    assert H.det()!=0 and (i&j)==0
    return [s.trace(H.adjugate()*B.T*u*B) for u in units]
ids=[(1,2),(1,4),(1,8),(1,14),(2,4),(2,8),(2,13),(3,12),(4,8),(4,11)]
v=s.Matrix([row(i,j,g) for i,j in ids]).det()
print('Uniform signed area Jacobian at ten non-null hinges',v)
assert v==s.Rational(1024,243)
P=s.ones(4)
for i in range(3):P[i,i+1]+=1
for r in [-s.Rational(1,3),-s.Rational(1,6)]:
    g=P.T*(s.eye(4)+r*s.ones(4))*P
    T=Counter()
    for order in orders:
        v=paths(order)
        H=[row(v[a]^v[b],v[b]^v[c],g) for a,b,c in combinations(corners,3)]
        T[abs(s.Matrix(H).det())]+=1
    assert 0 not in T
    print(r,'absolute simplex Jacobians on alternate subdivision',T)
