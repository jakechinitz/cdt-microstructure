"""Self-contained rational certificate. Input is the actual ordered simplex list
with incident edge metadata. Requires only Python and SymPy."""
import sympy as sp
from pathlib import Path
import json,itertools
from fractions import Fraction
here=Path(__file__).resolve().parent
a,b,c,d,x,y,z=sp.symbols('a b c d x y z')
variables=[a,b,c,d,None,None,None,None,x,y,z]
classes=[(3,1),(4,2),(5,3),(6,4),None,None,None,None,(4,Fraction(4,3)),(5,Fraction(5,2)),(6,Fraction(11,3))]
P=(-sp.ones(4,1)).row_join(sp.eye(4))
indices=[4,5,6,10,11,12,15,16,18,20,21,23]
def equations(rows):
    F={};E={}
    for h in indices:
        row=rows[h];M=sp.zeros(5)
        assert row['count']>0
        for k,(i,j) in enumerate(itertools.combinations(range(5),2)):
            label=row['q'][k]
            if label<0:
                assert row['unit'][k]==-1 and label<=-2
                assert classes[-label-2]==(row['ticks'][k],Fraction(row['rank_sum'][k],row['incidence'][k]))
                val=variables[-label-2]
                assert val is not None
            else:
                assert label==3*row['unit'][k]
                val=label
            M[i,j]=M[j,i]=val
        H=-P*M*P.T
        t=sp.Matrix(row['ticks'][:4])
        F[h]=H.det(method='domain-ge').expand()
        E[h]=(H+2*t*t.T).det(method='domain-ge').expand()
    return F,E
def verify(rows):
    F,E=equations(rows)
    identities=[(18,20,288*(d-12)*(a+c-d-6)),(20,21,288*(c-33)*(b-c-15)),
                (6,18,288*(z-d)*(a+c+6-d-z)),(5,6,288*(y-c)*(b+z+6-c-y)),
                (4,5,288*(x-b)*(a+y+6-b-x))]
    for k,j,f in identities:
        assert (F[k]-F[j]-f).expand()==0
    # Split the two exact difference equations into four branches. Project
    # their remaining equations onto b and count the real roots exactly.
    candidates=[];killed=0
    for C,D in itertools.product([sp.Integer(33),b-15],[sp.Integer(12),a+c-6]):
        def sub(u):return u.subs(d,D).subs(c,C)
        G=sp.groebner([sub(F[v]) for v in (12,16,18,20,21)],a,b,domain=sp.QQ)
        assert len(G)==2 and set(G[1].free_symbols)=={b}
        for f,m in sp.factor_list(G[1])[1]:
            n=sp.Poly(f,b).count_roots(-sp.oo,sp.oo)
            if not n:continue
            r=sp.rem(G[0],f,b)
            assert sp.degree(r,a)==1 and r.coeff(a)!=0 and not r.coeff(a).free_symbols
            A=sp.cancel(-r.subs(a,0)/r.coeff(a))
            if any(sp.rem(sub(E[i]).subs(a,A),f,b)==0 for i in [12,16,18,20,21]):
                killed+=n;continue
            candidates.append((A,C,sub(d).subs(a,A),f,n))
    print('Real roots excluded by zero Euclidean volume:',killed)
    print('Remaining necessary cases:',candidates)
    assert len(candidates)==1
    A,C,D,f,n=candidates[0]
    assert n==1 and f==b**3-60*b**2+1008*b-6912 and A==b**2/12-3*b+33 and C==b-15 and D==12
    # For each of the remaining 8 branches, one nonzero polynomial modulo
    # the irreducible cubic suffices. No rounded roots enter the proof.
    assert sp.Poly(f,b).is_irreducible
    for Z in [D,A+C+6-D]:
        for Y in [C,b+Z+6-C]:
            for X in [b,A+Y+6-b]:
                sub={a:A,c:C,d:D,x:X,y:Y,z:Z}
                for k in [11,10,15,23,4,5,6]:
                    if sp.rem(F[k].xreplace(sub),f,b)!=0:
                        print('Excluded branch using shape',k);break
                else:raise AssertionError(sub)
    print('PASS. No nondegenerate real length table on these seven classes.')
if __name__=='__main__':
    verify(json.loads(sorted(here.glob('forms_5_*.json'))[-1].read_text()))
