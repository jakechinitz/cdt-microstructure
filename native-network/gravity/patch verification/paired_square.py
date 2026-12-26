"""Certificate over Q by reduction at a good prime. No floating point or sampling.
Eight cells, ports numbered by the opposite part of K4,4."""
from math import comb
import numpy as np
import sympy as s
from itertools import product
p=10007
assert s.isprime(p)
w=np.array([pow(comb(6,i),-1,p) for i in range(7)],dtype=np.int64)
def invariant(k):
    t=np.zeros((7,)*4,dtype=np.int64)
    pairs=[(0,1)]*k+[(2,3)]*k+[(0,2)]*(6-k)+[(1,3)]*(6-k)
    t[0,0,0,0]=1
    for i,j in pairs:
        t=(np.roll(t,1,j)-np.roll(t,1,i))%p
    return t
def mat(a):return s.Matrix(a.tolist())
P=np.stack([invariant(i) for i in range(7)]).reshape(7,-1)
ww=np.kron(np.kron(w,w)%p,np.kron(w,w)%p)%p
G=((P*ww%p)@P.T)%p
gi=np.array(mat(G).inv_mod(p).tolist(),dtype=np.int64)
assert np.array_equal(gi@G%p,np.eye(7))
def cell(t):
    # Invariant projection of coherent labels (1,0),(1,t),(0,1),(1,1).
    a=np.array([(-t)**k*(1-t)**(6-k)%p for k in range(7)],dtype=np.int64)
    c=gi@a%p
    A=(c@P%p).reshape((7,)*4)
    return A
def contracted(A,external):
    for j in range(4):
        if j!=external:
            v=[1]*4;v[j]=7
            A=(np.flip(A,j)*(w*(-1)**np.arange(7)).reshape(v))%p
    return A
def cube(params):
    # K4,4 minus u0-v0 and u1-v1. u_i ports ordered v0,..,v3 and vice versa.
    # Along each H.12 pair u_i,v_(i+1) use the same invariant vector.
    U=[cell(t) for t in params]
    V=[np.swapaxes(U[j-1],(j-1)%4,j) for j in range(4)] # common leg aligned
    U=[contracted(A,i if i<2 else None) for i,A in enumerate(U)]
    # project external u0,u1 legs to 0,6. v0,v1 retained free.
    # U rows: .abc d.ef ghij klmn; V rows: .dgk a.hl beim cfjn
    W=np.einsum('abc,beim->aceim',U[0][0],V[2])%p
    W=np.einsum('aceim,def->acimdf',W,U[1][:,6])%p
    W=np.einsum('acimdf,cfjn->adijmn',W,V[3])%p
    W=np.einsum('adijmn,ghij->admngh',W,U[2])%p
    W=np.einsum('admngh,klmn->adghkl',W,U[3])%p
    W=np.einsum('adghkl,xdgk->ahlx',W,V[0])%p
    W=np.einsum('ahlx,ayhl->xy',W,V[1])%p
    assert np.array_equal(W,np.fliplr(np.diag(np.diag(np.fliplr(W)))))
    return np.diag(np.fliplr(W))
if __name__=='__main__':
    params=[(2,3,4,t) for t in range(2,9)]
    Q=mat(np.stack([cube(t) for t in params]))
    print(Q)
    print('Gram det mod p',mat(G).det()%p,'certificate det mod p',Q.det()%p)
    assert Q.det()%p
