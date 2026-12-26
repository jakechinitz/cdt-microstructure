"""Rank five bit section, compact tetrahedra. Each face shared by matching its three moving bits and all fixed answers."""
from itertools import combinations,islice
from numba import njit
import numpy as np

def template(k):
    tags=[];starts=[]
    for j in range(4):
        J=[i for i in range(4) if i!=j]
        for a in range(2):
            if not 0<=k-a<3:continue
            first=len(tags)
            v=[]
            for S in combinations(J,k-a):
                y=(a<<j)+sum(1<<q for q in S)
                for q in J:
                    if q not in S:v.append((y,y+(1<<q)))
            for x,y in combinations(v,2):
                if x[0]==y[0] or x[1]==y[1]:
                    for z in (x,y):tags.append((z,(x,y),2*j+a))
            starts.append((j,a,first,len(tags)-first))
    G=np.full((len(tags),3),-1,np.int32)
    for r in range(3):
        pairs={}
        for i,x in enumerate(tags):
            key=x[:r]+x[r+1:]
            if key in pairs:
                other=pairs.pop(key)
                G[i,r]=other;G[other,r]=i
            else:pairs[key]=i
        assert not pairs
    assert len(tags) in (24,72)
    return G,starts
templates=[template(k) for k in range(4)]
def cuts(m,seed,t,ordered=False):
    assert m<=62
    d=np.random.default_rng(453019+seed).normal(size=(m,5))
    d*=np.sign(d[:,:1]);d/=np.linalg.norm(d,axis=1)[:,None]
    it=combinations(range(m),4)
    weights=1<<np.arange(m);full=(1<<m)-1
    data=[]
    while True:
        a=np.array(list(islice(it,8192)))
        if len(a)==0:break
        if ordered:
            b=np.logical_xor.reduce(np.arange(m)[None,:,None]<a[:,None,:],axis=2)
            b[np.arange(len(a))[:,None],a]=False
            n=np.zeros((len(a),5))
        else:
            x=d[a]
            n=np.column_stack([(-1)**i*np.linalg.det(np.delete(x,i,axis=2)) for i in range(5)])
            n/=np.linalg.norm(n,axis=1)[:,None]
            s=n@d.T;s[np.arange(len(a))[:,None],a]=1
            assert abs(s).min()>1e-12
            b=s<0
        h=b.sum(1)
        mask=b@weights
        for bits,k,normal in ((mask,t-h,n),(full-mask-weights[a].sum(1),t-m+4+h,-n)):
            ok=(k>=0)&(k<4)
            if ok.any():data.append((a[ok],bits[ok],k[ok],normal[ok,1:]))
    A,B,K,N=[np.concatenate(q) for q in zip(*data)]
    if not ordered:N/=np.linalg.norm(N,axis=1)[:,None]
    return A,B,K,N
@njit
def validate(G):
    for i in range(len(G)):
        for r in range(4):
            k=G[i,r];assert k>=0 and k!=i and G[k,r]==i
            for s in range(r):assert G[i,s]!=k
@njit
def pair(G,p,q,size):
    for i in range(len(p)):
        for j in range(size[i]):
            G[p[i]+j,3]=q[i]+j;G[q[i]+j,3]=p[i]+j
def mesh(m,seed,t,ordered=False):
    A,B,K,N=cuts(m,seed,t,ordered)
    n=len(K)
    off=np.r_[0,np.cumsum(np.where((K==0)|(K==3),24,72))].astype(np.int32)
    G=np.full((off[-1],4),-1,np.int32)
    records=[]
    for k,(graph,faces) in enumerate(templates):
        ids=np.where(K==k)[0]
        for i in range(len(graph)):
            G[off[ids]+i,:3]=off[ids,None]+graph[i]
        for j,a,pos,le in faces:
            tr=np.delete(A[ids],j,1)@np.array([1,m,m*m])
            records.append((tr,B[ids]+(a<<A[ids,j]),off[ids]+pos,np.full(len(ids),le,np.int32),ids))
    tr,base,start,size,ids=[np.concatenate(q) for q in zip(*records)]
    p,q=np.lexsort((base,tr)).reshape(-1,2).T
    assert np.all((tr[p]==tr[q])&(base[p]==base[q])&(size[p]==size[q])&(ids[p]!=ids[q]))
    assert not ((tr[p[1:]]==tr[p[:-1]])&(base[p[1:]]==base[p[:-1]])).any()
    pair(G,start[p],start[q],size[p])
    validate(G)
    return G,off,N,(ids[p],ids[q],size[p])
@njit
def bfs(G,sources,targets):
    n=len(G)
    queue=np.empty(n,np.int32);d=np.empty(n,np.int32)
    D=np.empty((len(sources),len(targets)),np.int32)
    hist=np.zeros(n,np.int64)
    maxd=0
    for i,s in enumerate(sources):
        d[:]=-1;queue[0]=s;d[s]=0
        a=0;b=1
        while a<b:
            x=queue[a];a+=1;dx=d[x]
            hist[dx]+=1;maxd=max(maxd,dx)
            for y in G[x]:
                if d[y]<0:d[y]=dx+1;queue[b]=y;b+=1
                else:assert d[y]!=dx
        assert b==n
        for j,u in enumerate(targets):D[i,j]=d[u]
    return D,hist[:maxd+1].copy()
if __name__=='__main__':
    import bridge_mesh
    from bridge import counts,cyclic
    old=bridge_mesh.distances
    for m in [5,8,11,14]:
        y,F=counts(m,31,True)
        for t in range(m):
            G,off,N,_=mesh(m,31,t)
            assert len(G)==y[t]
            def audit(H,s,b):
                assert np.array_equal(H,G)
                return 0.
            bridge_mesh.distances=audit
            bridge_mesh.graph(F[::2]+F[1::2],t)
            assert len(mesh(m,31,t,True)[0])==cyclic(m)[t]
        print('matched all cuts',m,flush=True)
