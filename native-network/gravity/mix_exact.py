"""Finite symbolic identities only. No evolved configurations, random samples, fits or simulation."""
import sympy as s
from itertools import product
I=s.I
idx=range(4)
sign=[-1,1,1,1]
eta=s.diag(*sign)
def pair(W,d):
    # W is the coframe perturbation with first index lowered in orthonormal coordinates.
    T=lambda a,b,c:d[b]*W[a,c]-d[c]*W[a,b]
    V=[sum(sign[a]*T(a,a,b) for a in idx) for b in idx]
    A=B=0
    for a,b,c in product(idx,repeat=3):
        u=sign[a]*sign[b]*sign[c]*T(a,b,c)
        A+=u*s.conjugate(T(a,b,c))
        B+=u*s.conjugate(T(b,a,c))
    return s.Matrix([s.expand(x) for x in [A,B,sum(sign[b]*V[b]*s.conjugate(V[b]) for b in idx)]])
mix=s.Matrix([s.Rational(1,4),s.Rational(1,2),-1])
def skew(a,b):
    m=s.zeros(4);m[a,b]=1;m[b,a]=-1
    return m
q=s.Matrix([0,1,0,0])
M=s.Matrix.vstack(pair(skew(2,3),q).T,pair(skew(1,2),q).T)
print('two pure rotation tests',M,'null space',M.nullspace())
assert M.rank()==2 and M*mix==s.zeros(2,1)
# All 16 perturbation entries and covector components independent.
W=s.Matrix(4,4,s.symbols("w:16",real=True))
q=s.Matrix(s.symbols("q:4",real=True))
h=W+W.T
v=h*eta*q
q2=q.dot(eta*q)
tr=s.trace(eta*h)
R=(q*v.T+v*q.T-q2*h-tr*q*q.T)/2
G=R-eta*s.trace(eta*R)/2
target=-s.trace(eta*h*eta*G)/2
assert s.expand(pair(W,q).dot(mix)-target)==0
print('continuum identity, exact polynomial: zero residual')
# Four backward differences on one common site. A real action pairs the opposite modes.
r=s.sqrt(3)/3
E=s.Matrix([[s.Rational(1,3),r*a,r*b,r*c] for a,b,c in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]])
W=skew(3,1)+I*skew(3,2)
d=E.inv()*s.Matrix([2,1+I,0,0])
v=pair(W,d)
print('backward pair',v.T,'mix',v.dot(mix))
assert W+W.T==s.zeros(4) and v.dot(mix)==-3
# Exact continuous family D=(1-exp(-2ix),1-exp(-ix),0,0); use z on unit circle.
z=s.symbols('z')
d=E.inv()*s.Matrix([1-z*z,1-z,0,0])
res=s.factor(pair(W,d).dot(mix).subs(s.conjugate(z),1/z))
print('for z=exp(-ix):',res)
assert s.simplify(res.subs(z,-I))==-3
assert s.limit(res/(z-1)**2,z,1)==0
