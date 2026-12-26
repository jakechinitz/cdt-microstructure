"""Only integer widths enter the graph. For each B site store four A indices."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components,breadth_first_order
from functools import lru_cache
from pathlib import Path
from datetime import datetime
import json
root=Path(__file__).resolve().parent
def dest(name):
    o=root/datetime.now().strftime(name+'_%Y%m%d_%H%M%S_%f');o.mkdir()
    print(o.name,flush=True);return o
def save(path,obj):
    with path.open('x') as f:json.dump(obj,f,indent=1,default=lambda x:x.item(),allow_nan=False)
def layout(k):
    w=2*k.ravel().astype(np.int64)
    assert w.min()>=2
    ix=np.cumsum(w**3)-w**3
    return w,ix,int(np.sum(w**3))
@lru_cache(maxsize=256)
def tile(w,i):
    j,l=(i+1)%3,(i+2)%3
    ix=np.array([w*w,w,1])
    u,v=np.indices((w//2,w//2)).reshape(2,-1)*2
    start=(ix[j]*u+ix[l]*v)[:,None]
    end=start+ix[i]*(w-1)
    inc=np.array([ix[j],ix[l],ix[j]+ix[l]])
    return end+inc,end+np.array([0,ix[j],ix[l]]),end,start+inc,[0,j+1,l+1]
@lru_cache(maxsize=256)
def template(w):
    a=np.arange(w**3,dtype=np.int32).reshape((w,)*3)
    J=np.column_stack([a.ravel()]+[np.roll(a,-1,i).ravel() for i in range(3)])
    for i in range(3):
        out,back,src,dst,ports=tile(w,i)
        J[out,i+1]=back[:,[2,1,0]]
        J[src,ports]=dst
    return J
def match(p,q):
    m=min(p,q);idx=np.arange(m)
    def ids(n):
        a=((2*idx+1)*n)//(2*m)
        return (a[:,None]*n+a).ravel()
    return ids(p),ids(q)
def mesh(k):
    w,off,N=layout(k);n=len(w)
    assert N<2**31 and k.shape==(len(k),)*3 and len(k)>=2
    J=np.empty((N,4),np.int32)
    for s,m in zip(off,w):J[s:s+m**3]=template(int(m))+s
    for i in range(3):
        right=np.roll(np.arange(n).reshape(k.shape),-1,i).ravel()
        for a,b in enumerate(right):
            x,y=match(w[a]//2,w[b]//2)
            out,back,*_=tile(w[a],i)
            _,_,src,dst,ports=tile(w[b],i)
            J[off[a]+out[x],i+1]=off[b]+dst[y]
            J[off[b]+src[y],ports]=off[a]+back[x]
    return J
def reverse(J):
    N=len(J)
    assert J.min()==0 and J.max()==N-1
    assert np.all(np.diff(np.sort(J,axis=1),axis=1)>0)
    assert np.all(np.bincount(J.ravel(),minlength=N)==4)
    ptr=np.arange(0,4*N+1,4,dtype=np.int32)
    T=csr_matrix((np.ones(4*N,np.int8),J.ravel(),ptr),shape=(N,N)).T.tocsr()
    return T.indices.reshape((-1,4))
def both(J):
    r=reverse(J)
    return np.vstack([r+len(J),J])
def pos(k):
    w,off,N=layout(k);x=np.empty((2*N,3))
    for i,(s,d) in enumerate(zip(off,w)):
        a=np.indices((d,)*3).reshape(3,-1).T.copy()
        y=a.copy()
        for j in range(3):
            mask=(y[:,j]==d-1)&(a[:,(j+1)%3]%2==0)&(a[:,(j+2)%3]%2==0)
            y[mask,j]=-1
        z=np.array(np.unravel_index(i,k.shape))
        x[s:s+d**3]=z+a/d
        x[s+N:s+N+d**3]=z+(y+.25)/d
    return x/len(k)
def audit(k,flat=False):
    J=mesh(k);r=both(J);N=len(J)
    graph=csr_matrix((np.ones(r.size,np.int8),r.ravel(),np.arange(0,r.size+1,4,dtype=np.int32)),shape=(len(r),)*2)
    nc=connected_components(graph,directed=False,return_labels=False)
    assert nc==1,(k,nc)
    if flat:
        d=int(2*k.min()*len(k))
        x=pos(k)*d
        for i,u in enumerate(np.vstack([np.zeros(3),np.eye(3)])):
            dx=(x[J[:,i]]-x[N:]+.25-u+d/2)%d-d/2
            assert abs(dx).max()<1e-9
    return dict(sites=len(r),min=int(k.min()),max=int(k.max()),flat=flat)
if __name__=='__main__':
    from itertools import product
    o=dest('tiles');rows=[]
    for w in [1,2,3,5,9]:rows.append(audit(np.full((3,)*3,w),True))
    for mask in product([1,2],repeat=8):rows.append(audit(np.array(mask).reshape((2,)*3)))
    rng=np.random.default_rng(2451)
    for _ in range(32):rows.append(audit(rng.integers(1,6,(3,)*3)))
    save(o/'graphs.json',rows);print(len(rows),'graphs passed')
