from causal import *
from types4 import V,E,labels,reps,det,status,x,choose
from edge_move import refine,inverse
import sympy as sp
import json
def exact():
    for a in (1,7):
        passed={m for m in set(reps.values()) if status(m,a)=='OK'}
        for m in range(1024):
            d=split(V,set(labels(m)))
            assert (d is not None and (a==1 or 0 not in d.values()))==(reps[m] in passed)
        count=0
        for m in passed:
            T=set(labels(m))
            D=sp.Matrix(5,5,lambda i,j:0 if i==j else -a if edge(i,j) in T else 1)
            for k in (1,2,3,4):
                for F in choose(V,k):
                    if any(e in T for e in edges(F)):continue
                    # Gram in the normal space at the centroid of the base face
                    f=sp.eye(5)[:,list(F)]
                    q=f*sp.ones(k,1)/k
                    M=-D/2
                    B=f[:,1:]-f[:,0]*sp.ones(1,k-1)
                    if k>1:M=M-M*B*(B.T*M*B).inv()*B.T*M
                    red=[v for v in V if v not in F and any(edge(v,i) in T for i in F)]
                    blue=[v for v in V if v not in F and v not in red]
                    for L,sign in [(red,-1),(blue,1)]:
                        for i in L:
                            for j in L:
                                u=sp.eye(5)[:,i]-q;v=sp.eye(5)[:,j]-q
                                assert sign*(u.T*M*v)[0]>0
                    count+=1
            for k in range(2,6):
                for F in choose(V,k):
                    p=sp.Poly(det(m,F),x)
                    assert len(p.real_roots())==p.degree()
        print('ratio',a,'classes',sorted(passed),'normal sectors',count)
def sphere(dim):
    from itertools import product
    return list(product(*[(2*i+1,2*i+2) for i in range(dim+1)]))
def selftest():
    # Cross-polytope sphere links with two opposite poles coloured timelike.
    for k in [1,2,3]:
        F=tuple(range(-k,0));link=sphere(4-k)
        assert normal_test(F,link,{(-1,1),(-1,2)})
        assert not normal_test(F,link,{(-1,1)})
        assert not normal_test(F,link,{(-1,1),(-1,2),(-1,3)})
    z=json.load(open('birth.json'))
    old,T,new,flip=[set(map(tuple,z[k])) for k in ('original','oldT','inserted','newT')]
    K=(old-set(map(tuple,z['removed'])))|new
    assert check(K,flip,1)[0]=='ok' and check(K,flip,7)[0]=='type'
    assert inverse(K,flip,20)==(old,T)
    assert check(K-{min(K)},flip)[0]=='wall'
    print('PASS')
if __name__=='__main__':exact();selftest()
