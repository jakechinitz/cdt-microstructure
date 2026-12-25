"""Surface propagator for the 21 changeable bonds, with true partial-cell costs."""
import numpy as np
from scipy import sparse as sp
from itertools import permutations
from functools import lru_cache
@lru_cache(None)
def interior():
    # K5,5 minus a perfect matching, cut (0,1), connect both loose ends to host.
    edges=[(i,5+j) for i in range(5) for j in range(5) if i!=j and (i,j)!=(0,1)]+[(0,11),(10,6)]
    def table(seq):
        w=[0]
        for a in seq:w.extend([x+(1<<a) for x in w])
        return np.array(w,dtype=np.int32)
    reps=np.full((2048,1024),1<<21,np.int32)
    for flip in (0,1):
        for rest in permutations([2,3,4]):
            p=[flip,1-flip,*rest]
            perm=[edges.index((p[j-5],5+p[i]) if flip else (p[i],5+p[j-5])) for i,j in edges[:19]]+[19+flip,20-flip]
            np.minimum(reps,table(perm[:10])[None,:]+table(perm[10:])[:,None],out=reps)
    reps=reps.reshape(-1)
    size=np.bincount(reps)
    roots=np.flatnonzero(size)
    lut=np.zeros(len(size),np.int32)
    lut[roots]=np.arange(len(roots))
    group=lut[reps]
    mass=size[roots]
    cost=np.zeros(len(roots))
    for i in range(12):
        mask=sum(1<<j for j,e in enumerate(edges) if i in e)
        assert mask.bit_count()==(4 if i<10 else 1)
        cost+=((roots&mask)!=mask)&(((roots&mask)!=0)|(i>=10))
    assert cost[0]==2 and cost[-1]==0
    m=len(mass)
    r=np.arange(m,dtype=np.int32)
    targets=np.stack([group[roots^(1<<j)] for j in range(21)])
    A=sp.coo_matrix((np.ones(targets.size),(np.tile(r,21),targets.ravel())),shape=(m,m)).tocsr()
    S=sp.diags(np.sqrt(mass))
    H=S@A@sp.diags(1/np.sqrt(mass))
    assert abs(H-H.T).max()<1e-12
    q=H[1:-1,:][:,[0,m-1]].toarray()/np.sqrt(21)
    assert np.allclose(q.T@q,np.eye(2))
    print('21-bond masks',sum(mass),'orbits',m,flush=True)
    return H[1:-1,1:-1].tocsr(),q,cost[1:-1]
@lru_cache(None)
def blocks(cost,steps=210):
    H,q,C=interior()
    H=H+sp.diags(cost*C)
    prev=0.;p=np.zeros_like(q);A=np.zeros((steps*2,steps*2))
    # Preserve the two boundary vectors. The resulting Jacobi chain matches
    # both surface moments through degree 2*steps-1 in exact arithmetic.
    for i in range(steps):
        z=H@q-p
        a=q.T@z
        a=(a+a.T)/2
        z-=q@a
        v,b=np.linalg.qr(z,mode='reduced')
        j=i*2
        A[j:j+2,j:j+2]=a
        if i+1<steps:
            A[j+2:j+4,j:j+2]=b
            A[j:j+2,j+2:j+4]=b.T
        p=q@b.T
        q=v
    return A
