"""Exact local geometry only. No histories or sampler outputs are inputs."""
import sympy as s
from itertools import combinations,product
from pathlib import Path
import hashlib
a,r,n,m=s.symbols("alpha r n m",positive=True)
paper=Path(__file__).resolve().parents[3]/'01 Current Papers'/'Full'/'Entropic Scalar EFT.tex'
print('paper SHA256',hashlib.sha256(paper.read_bytes()).hexdigest())
def det(p,q):
    def d(i,j):
        i,j=sorted([i,j])
        return 0 if i==j else a if i<p<=j<p+q else 1
    M=s.Matrix(4,4,lambda i,j:d(0,i+1)+d(0,j+1)-d(i+1,j+1))
    return s.factor(M.det())
A=(1+3*r**2)/4
one=a*(4-a)/3
two=(4*a-1)/3
assert s.factor(two.subs(a,A)-r**2)==0
assert s.solve(one-1,a)==[1,3] and two.subs(a,3)==s.Rational(11,3)
expected={(1,2):19,(1,3):19,(1,4):11,(2,2):27,(2,3):19}
for p,q in expected:
    t=det(p,q)
    assert t.subs(a,1)==5 and -t.subs(a,-1)==expected[p,q]
    if p+q<5:
        # Each retained type with an isolated vertex has both one-T and two-T triangles.
        edges=lambda i,j:int(i<p<=j<p+q)
        ts={sum(edges(i,j) for i,j in combinations(tri,2)) for tri in combinations(range(5),3)}
        assert {1,2}<=ts
    print((p,q),'det(2G_E)=',t,'L radicand at equal magnitudes',-t.subs(a,-1))
X,Y=[s.expand(-det(p,q).subs(a,-A)) for p,q in [(1,4),(2,3)]]
assert (X,Y)==(6*r**2+5,9*r**2+10)
assert s.solve(det(1,4)-det(2,3),a)==[1]
assert s.simplify((A+s.Rational(7,12))/(A+s.Rational(3,8))-2*Y/(3*X))==0
print('L radicands',X,Y)
# Complete residue split for coprime numerator and denominator, modulo 3.
for i,j in product(range(3),repeat=2):
    if j:
        assert (6*i*i+5*j*j)%3==2 and (9*i*i+10*j*j)%3==1
    if i: # m=3j, so the two reduced radicands have valuations 1 and 2.
        assert (2*i*i+15*j*j)%3 and (i*i+10*j*j)%3
assert {u*u%3 for u in range(3)}=={0,1}
print('All symbolic and residue checks passed.')
