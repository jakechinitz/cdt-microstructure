"""Discrete, uniform random rank-four arrangements. Sample far observers by placing the angular frame, then use actual links."""
import numpy as np,csv
from itertools import combinations
from math import comb
def build(m,seed):
    d=np.random.default_rng(6180+seed).normal(size=(m,4))
    B=np.array(list(combinations(range(m),3)))
    U=d[B]
    n=np.column_stack([(-1)**i*np.linalg.det(np.delete(U,i,axis=2)) for i in range(4)])
    x=n@d.T
    x[np.arange(len(B))[:,None],B]=-1
    weights=1<<np.arange(m)
    Z=(x>0)@weights
    y=(Z[:,None]+weights[B]@((np.arange(8)[:,None]>>np.arange(3))%2).T).ravel()
    V=np.unique(np.r_[y,(1<<m)-1-y])
    assert len(V)==2*sum(comb(m-1,j) for j in range(4))
    mask=np.zeros(len(V),np.int64)
    for bit in weights:
        target=V^bit
        ids=np.clip(np.searchsorted(V,target),0,len(V)-1)
        mask[V[ids]==target]|=bit
    assert np.bitwise_count(mask).min()>=4
    return d,weights,V,mask
def trial(m,seed,runs):
    d,w,V,mask=build(m,seed)
    Q=np.linalg.qr(np.random.default_rng(78+seed).normal(size=(runs,4,4)))[0]
    b0,b1,b2,_=Q.transpose(2,0,1)
    theta=np.pi/6
    def lookup(P):
        target=((P@d.T)>0)@w
        j=np.searchsorted(V,target);assert (V[j]==target).all()
        return j
    a,b=[lookup(b0*np.cos(theta/2)+sign*b1*np.sin(theta/2)) for sign in [-1,1]]
    frames=np.array([0,10,30,60,90])
    ix=[lookup(b1*np.cos(np.radians(t))+b2*np.sin(np.radians(t))) for t in frames]
    # A radius-one Hamming ball commits exactly the coordinates of the incident links.
    # The membership rule for a radius-two ball is the union of those of all neighbours.
    active=mask.copy()
    for j in w:
        pos=np.flatnonzero(mask&j)
        active[pos]|=mask[np.searchsorted(V,V[pos]^j)]
    for r,M in enumerate([mask,active],1):
        A=M[a];B=M[b]
        for t,j in zip(frames,ix):
            links=mask[j];n=np.bitwise_count(links).sum()
            one=np.bitwise_count(links&A).sum()+np.bitwise_count(links&B).sum()
            both=np.bitwise_count(links&A&B).sum()
            yield [m,seed,r,t,runs,n,one,both,1-both/one,np.bitwise_count(A&B).mean()]
if __name__=='__main__':
    with open('actual_share.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m seed radius angle frames links summed shared ratio intersection'.split())
        for m in [30,60]:
            for seed in range(10):
                w.writerows(trial(m,seed,5000));f.flush()
            print(m,flush=True)
