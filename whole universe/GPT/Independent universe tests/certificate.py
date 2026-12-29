"""Rational witness for the concentrated move chain. Original site names only
in this separate analytic control. Does not fill in a failed blind profile."""
from catalogue import *
from edge_move import refine
from fractions import Fraction as Q
from functools import lru_cache
import sympy as sp
@lru_cache(None)
def Ginv(p):
    M=sp.zeros(5)
    for (i,j),t in zip(C(range(5),2),p):M[i,j]=M[j,i]=(-1 if t else 1)
    return sp.Matrix(4,4,lambda i,j:(M[0,i+1]+M[0,j+1]-M[i+1,j+1])/2).inv()
A,B=sp.symbols('A B')
D=sp.Matrix([A,B,0,0])
def test(norm,K):
    G=Ginv(tuple((i,j) in K for i,j in C(range(5),2)))
    assert sp.simplify((D.T*G*D)[0]-norm)==0
test(-4*(2*A**2-7*A*B+2*B**2)/11,{(1,2)})
test(-4*(2*A**2-A*B-4*B**2)/11,{(0,1),(1,2),(1,3),(1,4)})
rho=(7-sp.sqrt(33))/4
result={'consecutive_ratio':float(rho),'lower_bound_32':float((1-rho)/rho**15)}
for nt in (4,7):
    K,T=seed(nt);u,v=0,5;time={i:Q(i//5) for i in range(5*nt)}
    for j in range(1,33):
        K,T,u=refine(K,T,(min(u,v),max(u,v)))
        time[u]=1-Q(1,4**j)
    def dt(i,j):
        z=time[j]-time[i]
        return z-nt if z>nt/2 else z+nt if z< -nt/2 else z
    tag,d=check(K,T)
    assert tag=='ok'
    assert len({sp.sign(dt(i,j))*a for (i,j),a in d.items()})==1
    assert min(abs(dt(i,j)) for i,j in T)>0
    val=[]
    for s in K:
        inv=Ginv(tuple(e in T for e in C(s,2)))
        g=sp.Matrix([dt(s[0],v) for v in s[1:]])
        for i,j,k in C(s,3):assert dt(i,j)+dt(j,k)==dt(i,k)
        v=sp.factor((g.T*inv*g)[0])
        assert v<0
        val.append(v)
    result[nt]=dict(n4=len(K),largest_norm=str(max(val)),min_tick=str(min(abs(dt(*e)) for e in T)))
print(result)
with open('certificate.json','x') as f:json.dump(result,f,indent=2)
