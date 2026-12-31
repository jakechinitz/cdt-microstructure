import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np, math, json, sys
from itertools import permutations
from pathlib import Path
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'Bottlenecks across scales'))
import study
from slab_check import read
def flat(L):
    strides=L**np.arange(4)
    p=np.indices((L,)*4).reshape(4,-1).T
    z=np.eye(4,dtype=int)
    return p[:,0],np.vstack([(((p[:,None,:]+np.vstack((np.zeros(4,int),np.cumsum(z[list(t)],axis=0))))%L)@strides[::-1]) for t in permutations(range(4))])
def prism(t,L):
    n=t.max()+1
    # Shuffle vertex order once to avoid an ordering correlated with a join.
    t=np.sort(np.random.default_rng(1249).permutation(n)[t],axis=1)
    x=np.vstack([np.hstack((t[:,:k],n+t[:,k-1:])) for k in range(1,5)])
    return np.repeat(np.arange(L),n),np.vstack([(x+j*n)%(L*n) for j in range(L)])
def glue(v,x):
    ids=np.arange(len(v))+len(v);ids[x[0]]=x[0]
    return np.concatenate([v,v]),np.vstack((x[1:],ids[x[1:]]))
def references():
    for L in [6,7,8]: yield 'flat'+str(L),*flat(L)
    a=study.src.round600()[0]
    for L in [12,24,48]:yield 'regular'+str(L),*prism(a,L)
    for L in [12,24]:yield 'pinched'+str(L),*prism(study.join(a),L)
    yield 'joined4',*glue(*prism(a,12))

def graph(v,x):
    # Exactly pair all tetrahedra, retaining the index of the omitted vertex.
    n=len(x)
    assert len(v)<65536 and v.min()==0
    xx=np.sort(x.astype(np.int64),axis=1)
    assert (np.diff(xx,axis=1)>0).all()
    tt=v[xx];K=int(v.max()+1)
    lo=tt.min(axis=1)
    base=np.where(tt.max(axis=1)-lo>1,K-1,lo)
    high=(tt-base[:,None])%K
    k=high.sum(1)
    assert high.max()==1 and k.min()>=1 and k.max()<=4
    keys=np.empty((n,5),np.uint64)
    for j in range(5):
        a,b,c,d=(xx[:,i].astype(np.uint64) for i in range(5) if i!=j)
        keys[:,j]=(a<<48)|(b<<32)|(c<<16)|d
    order=np.argsort(keys.ravel())
    faces=keys.ravel()[order]
    assert (faces[::2]==faces[1::2]).all() and (faces[1:-1:2]!=faces[2::2]).all()
    ij=order.reshape(-1,2)
    u,w=ij[:,0]//5,ij[:,1]//5
    nb=np.empty(5*n,np.int32)
    nb[ij[:,0]]=w;nb[ij[:,1]]=u
    nb=nb.reshape(n,5)
    assert (np.diff(np.sort(nb,axis=1),axis=1)>0).all()
    G=csr_matrix((np.ones(5*n),nb.ravel(),np.arange(0,5*n+1,5)),shape=(n,n))
    assert connected_components(G,directed=False,return_labels=False)==1
    return xx,base,k,high,faces[::2].copy(),ij,nb,G
@njit
def findkey(arr,z):
    i=np.searchsorted(arr,z)
    return i if i<len(arr) and arr[i]==z else -1
@njit
def exact(f,ij,x,nb):
    n=len(x);cand=0;sep=0;maxside=0
    mask=np.full(n,-1,np.int64);mark=mask.copy()
    queue=np.empty(n,np.int64)
    arr=np.empty(5,np.int64)
    for i in range(len(f)):
        abc=f[i]>>np.uint64(16)
        j=i+1
        while j<len(f) and (f[j]>>np.uint64(16))==abc:
            # a b c d and a b c e with e>d.
            e=f[j]&np.uint64(65535)
            aa=ij[i,0]//5;bb=ij[i,1]//5
            j+=1
            if x[aa,4]==e or x[bb,4]==e:continue
            last=(f[i]&np.uint64(65535))<<np.uint64(16)|e
            idx=findkey(f,(f[i]&np.uint64(0xffffffff00000000))|last)
            if idx<0:continue
            arr[0]=i;arr[1]=j-1;arr[2]=idx
            arr[3]=findkey(f,(f[i]&np.uint64(0xffff000000000000))|((f[i]&np.uint64(0xffff0000))<<np.uint64(16))|last)
            if arr[3]<0:continue
            arr[4]=findkey(f,((f[i]&np.uint64(0xffffffff0000))<<np.uint64(16))|last)
            if arr[4]<0:continue
            cand+=1
            for r in arr:
                a=ij[r,0]//5;b=ij[r,1]//5
                assert mask[a]<0 and mask[b]<0
                mask[a]=b;mask[b]=a
            queue[0]=aa;mark[aa]=cand;head=0;tail=1
            while head<tail:
                y=queue[head];head+=1
                for z in nb[y]:
                    if mask[y]!=z and mark[z]!=cand:
                        queue[tail]=z;mark[z]=cand;tail+=1
            if tail<n:
                sep+=1;maxside=max(maxside,min(tail,n-tail))
            for r in arr:
                a=ij[r,0]//5;b=ij[r,1]//5
                mask[a]=-1;mask[b]=-1
    return cand,sep,maxside
@njit
def balls(nb,starts):
    n=len(nb);q=np.empty(n,np.int32);seen=np.full(n,-1,np.int32)
    d=np.empty(n,np.int32);hist=np.zeros(n,np.int64)
    for j,x in enumerate(starts):
        q[0]=x;seen[x]=j;d[x]=0;head=0;tail=1
        while head<tail:
            y=q[head];head+=1;hist[d[y]]+=1
            for z in nb[y]:
                if seen[z]!=j:
                    q[tail]=z;seen[z]=j;tail+=1;d[z]=d[y]+1
        assert tail==n
    return hist
def radius(nb,rng):
    n=len(nb);h=balls(nb,rng.choice(n,96,replace=False))
    counts=h[:np.nonzero(h)[0][-1]+1].cumsum()/96
    r=np.arange(len(counts))
    def slope(lo,hi):
        m=(counts>=n*lo)&(counts<=n*hi)&(r>0)
        return np.polyfit(np.log(r[m]),np.log(counts[m]),1)[0] if m.sum()>=3 else np.nan
    return dict(ball=slope(.005,.10),ball_alt=slope(.01,.15),
                **{'r'+str(p):np.interp(p*.01*n,counts,r) for p in [1,5,10,25,50]}),counts.tolist()
