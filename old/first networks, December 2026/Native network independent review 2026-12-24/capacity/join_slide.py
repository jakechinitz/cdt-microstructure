"""Can one slide an instantaneous join between fixed-size transfers?
Can any dressing on the 64-configuration family remove leakage?
"""
from join_time import *
import sympy as sp
def fixed(rows,ns,a):
    rr=list(make(rows,'all',0,26893,20,ns))
    assert [i for i,r in rr]==list(range(20))
    H=sp.Matrix([[r.get(j,0) for j in range(20)] for i,r in rr])
    print('fixed seed',H[0,0]/9000000,'incoming target',H[1,1]/9000000)
    print('raw outgoing from class 1',rr[1], 'inverse', [(i,r[1]) for i,r in rr if 1 in r])
    print('seed energy eigenvectors in full middle sector',19-(H[1:,1:]-H[0,0]*sp.eye(19)).rank())
    G=H[1:,1:]
    for family in [[1],[1,3,5,6,7,10,18,19]]:
        inside=[j-1 for j in family];outside=[j for j in range(19) if j not in inside]
        A=G.extract(inside,inside);L=G.extract(outside,inside)
        m=L.copy();seq=[]
        for _ in range(len(inside)):
            seq.append(m.rank())
            if seq[-1]==len(inside):break
            m=m.col_join(m*A)
        print('class set',family,'stacked leakage ranks',seq,'invariant dimension',len(inside)-seq[-1])
        if len(inside)>1:print('first independent leakage rows',[(i+1,list(L[k,:])) for k,i in enumerate(outside) if any(L[k,:])])
    n=np.array([float(H[j,1])*np.sqrt(a[1]/a[j])/9.e6 for j in range(2,20)])
    print('target leakage norm^2',n@n,'over tau^2',n@n/.514**2)
def series(rows,ns,a):
    for h5 in (1,5,-1):
        for b in [26893,0]:
            h=h5/5;beta=b/100000
            H,_=gen(rows,ns,a,30,h5,b,True)
            g=H[0,1];delta=H[1,1]-H[0,0]
            r=H[2:,1]@H[2:,1]
            assert np.isclose(g*g,40*h*h) and np.isclose(delta,12*.514-22*h-4*beta)
            assert np.isclose(H[20:,1]@H[20:,1],82*h*h)
            c=g*g*(delta**2+4*g*g+r)/12
            F=H@H
            c2=(F@F)[0,0]/12-H[0,0]*(H@F)[0,0]/3+F[0,0]**2/4
            assert np.isclose(c,c2) and np.isclose(F[20:,0]@F[20:,0]/4,820*h**4)
            print('h beta',h,beta,'delta',delta,'P10 t4',c,'P30 t4',820*h**4)
    print('crossover',(12*.514-2*.26893)/22)
if __name__=='__main__':
    rows,ns,a,_=build()
    fixed(rows,ns,a)
    series(rows,ns,a)
