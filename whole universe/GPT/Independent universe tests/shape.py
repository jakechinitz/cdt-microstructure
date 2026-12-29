"""Origin-free roundness diagnostics. Input: simplex tuples, no dates or coordinates.
Distances in dual steps. Training origins set one scale. Frozen_R overrides for ensembles.
"""
import numpy as np
from itertools import combinations
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
def dual(K):
    # Input has passed topology/causality separately.
    ids={};r=[];c=[]
    for j,s in enumerate(K):
        for f in combinations(sorted(s),4):
            if f in ids:
                i=ids.pop(f);r.extend((i,j));c.extend((j,i))
            else:ids[f]=j
    if ids or not r:raise ValueError('open wall')
    n=len(K)
    A=csr_matrix((np.ones(len(r)),(r,c)),shape=(n,n))
    if np.any(A.data!=1) or np.any(np.diff(A.indptr)!=5):raise ValueError('dual incidence')
    return A
def sphere(t):
    u=np.cos(np.clip(t,0,np.pi))
    return .5-.75*u+.25*u**3
def score(train,test,G,binwidth=0.,frozen_R=None):
    # train/test are independent sets of origins x target distances, self-pairs omitted.
    if not np.isfinite(train).all() or not np.isfinite(test).all():raise ValueError('disconnected')
    med=float(np.median(train));R=2*med/np.pi if frozen_R is None else frozen_R
    if R<=0:raise ValueError('zero radius')
    y=np.sort(test.ravel());N=len(y);h=binwidth/2
    D=max(0,float((np.arange(1,N+1)/N-sphere((y+h)/R)).max()),float((sphere((y-h)/R)-np.arange(N)/N).max()))
    C=np.cos(G/R);eig=np.linalg.eigvalsh(C)
    fit=np.zeros_like(eig);fit[-5:]=np.maximum(eig[-5:],0)
    gram=float(np.linalg.norm(eig-fit)/np.linalg.norm(eig))
    grid=np.linspace(0,np.pi,25)
    cdfs=np.array([np.searchsorted(np.sort(a),grid*R,side='right')/len(a) for a in test])
    scatter=np.sqrt(cdfs.var(axis=0,ddof=1).mean())
    # Small balls only. Continuum controls use nominal units of length.
    r=np.arange(3,np.floor(.65*R)+1)
    n=np.searchsorted(y,r,side='right')
    valid=n>=50
    dim=float(np.polyfit(np.log(r[valid]+h),np.log(n[valid]),1)[0]) if valid.sum()>=4 else None
    return dict(median=med,R=float(R),cdf=D,gram=gram,origin_scatter=float(scatter),local_dimension=dim,
                screen='unresolved' if med<12*max(1,binwidth) else ('compatible' if D<=.05 and gram<=.15 else 'reject')),cdfs
def probe(K,seed=735,origins=96,landmarks=128,frozen_R=None):
    A=dual(K);n=A.shape[0]
    if n<20:raise ValueError('too small')
    l=min(landmarks,n//3);r=min(origins,(n-l)//2)
    pick=np.random.default_rng(seed).choice(n,2*r+l,replace=False)
    # Stream source rows in blocks to control peak memory.
    d=np.empty((2*r,n-1),np.float32)
    g=np.empty((l,l))
    for i in range(0,2*r+l,16):
        part=pick[i:i+16]
        B=shortest_path(A,method='D',directed=True,unweighted=True,indices=part)
        for k,(a,j) in enumerate(zip(B,part),i):
            if k<2*r:d[k]=np.delete(a,j)
            else:g[k-2*r]=a[pick[-l:]]
    z,profile=score(d[:r],d[r:],g,1.,frozen_R)
    return dict(z,N4=n),profile
if __name__=='__main__':
    import sys,json
    data=json.load(open(sys.argv[1]))
    K=data['simplices'] if type(data)==dict else data
    print(json.dumps(probe(K)[0],indent=2))
