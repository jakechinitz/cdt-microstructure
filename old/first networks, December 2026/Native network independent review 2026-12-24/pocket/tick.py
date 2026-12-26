"""Finite checks for the symbolic transition, plus fixed-volume asymptotic check.
Only the dimensions in this small matrix unit test are scaled down.
"""
from itertools import product
import numpy as np
from cap import cone,scale,X
assert __debug__

def activation():
    # Three code sectors, up to two extra blocks. Nonuniform mixed reference.
    # Use 2 levels per extra block in the unit test. Common background suppressed.
    p=np.array([.67,.33])
    state=[np.ones(1),p,np.kron(p,p)]
    # Reset including arbitrary old states and their correlations.
    for i,j in product(range(3),repeat=2):
        if abs(i-j)>1:continue
        d=len(state[i]);r=len(state[j])
        W=np.zeros((r,d,r,d)) # present, previous export, purifier, input
        for a,k in product(range(d),range(r)):
            W[k,a,k,a]=np.sqrt(state[j][k])
        U=W.reshape(-1,d)
        assert np.allclose(U.T@U,np.eye(d),rtol=0,atol=1e-14)
        for a,b in product(range(d),repeat=2):
            # Check all matrix units, including off-diagonals.
            old=np.zeros((d,d));old[a,b]=1
            out=(U@old@U.T).reshape(r,d,r,r,d,r)
            assert np.allclose(np.einsum('abcdbc->ad',out),np.diag(state[j])*(a==b))
            assert np.allclose(np.einsum('abcadc->bd',out),old)
    print("Seven directed stay/neighbor reset channels: replacement and full old-state recovery verified.")
    # Unitary dilation of a nearest-neighbor instrument. Edge flags are extra choices.
    P=np.array([[.6,.2,0],[.4,.5,.3],[0,.3,.7]])
    V=np.zeros((3,3,3))
    for i,j in product(range(3),repeat=2):
        V[j,i,i]=np.sqrt(P[j,i])
    assert np.allclose(V.reshape(9,3).T@V.reshape(9,3),np.eye(3))
    print("Tagged branch isometry residual",np.max(abs(V.reshape(9,3).T@V.reshape(9,3)-np.eye(3))))
    print("Modulus of forbidden common scalar overlap",np.sqrt(P[1,0]*P[1,2]))
    # Contrasting models: no dormant partners vs two fixed available pairs.
    def pur(n,spares):
        q=state[2 if spares else n]
        pair=np.zeros(4)
        pair[::4//len(q)]=np.sqrt(q)
        return np.diag(pair)
    for spares in (False,True):
        v=[pur(i,spares) for i in range(3)]
        for n,z in enumerate(v):
            r=2**n
            # Trace inactive slots and purifier, keep only active sites.
            assert np.allclose(np.einsum('abcb->ac',(z@z.T).reshape(r,4//r,r,4//r)),np.diag(state[n]))
        print("Prepared inactive partners",spares,"reference overlaps",np.round([[np.sum(x*y) for y in v] for x in v],6).tolist())

def stretch():
    # As R grows, the apex has projection R*u, height fixed at .2.
    u=np.array([0.,1.,1.])
    slope=np.r_[u,0.]@np.linalg.inv(np.c_[X,np.ones(4)])
    terms=[]
    counts={(0,1):30,(0,2):60,(1,2):60,(0,3):40,(1,3):60,(2,3):40}
    for (i,j),n in counts.items():
        a,b=set(range(4))-{i,j}
        turns=.5 if slope[a]*slope[b]>0 else 0.
        terms.append((n-240*turns)*np.linalg.norm(np.cross(X[i]-X[j],u))/2)
    coeff=scale*sum(terms)
    print("Barycentric slopes",slope,"limiting end bits / R",coeff)
    assert coeff>4.76
    for R in [1,4,16,64,256]:
        v=cone(.2,R*u)
        print("R, volume, end bits, bits/R",R,*np.round([v[1],v[-1],v[-1]/R],7))
    assert abs(v[-1]/R-coeff)<.01
if __name__=='__main__':
    activation()
    stretch()
