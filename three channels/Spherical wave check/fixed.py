from noise import *
from itertools import permutations,combinations
walls=np.array(list(combinations(range(5),4)))
I=np.eye(4,dtype='int64')
def mesh(L,sign,c=3):
    sizes=(c,c,L,L) if isinstance(c,int) else (*c,L,L)
    p=np.indices(sizes).reshape(4,-1).T
    bits=sign[p[:,2],p[:,3]] if sign.ndim==2 else sign[p[:,0],p[:,2],p[:,3]]
    assert np.all(abs(bits)==1)
    data=[]
    for order in permutations(range(4)):
        a,b=order.index(0),order.index(1)
        q=np.vstack([np.zeros(4,dtype='int64'),I[list(order)].cumsum(0)])
        r=p[:,None,:]+q
        if abs(a-b)==1:
            s=min(a,b)
            iz=(p[:,2]+q[s,2])%L
            it=(p[:,3]+q[s,3])%L
            change=(sign[iz,it] if sign.ndim==2 else sign[p[:,0],iz,it])>0
            # The two replacement triangles meet on the x-y diagonal.
            if a<b:r[change,s+2]=r[change,s]+I[1]
            else:r[change,s]=r[change,s+2]-I[1]
        assert np.allclose(abs(np.linalg.det(r[:,1:]-r[:,0,None])),1)
        data.append(np.ravel_multi_index((r%np.array(sizes)).transpose(2,0,1),sizes))
    v=np.vstack(data)
    assert len(np.unique(np.sort(v,axis=1),axis=0))==len(v)
    return p,v
def neighbors(v,n):
    keys=sortedkeys(v,walls,n)
    a=keys.ravel().argsort().reshape(-1,2)
    z=keys.ravel()[a]
    assert (z[:,0]==z[:,1]).all() and (np.diff(z[:,0])>0).all()
    b=np.empty(len(v)*5,dtype=int);b[a]=a[:,::-1]//5
    return b.reshape(len(v),5)[:,::-1]
def marker(g,sizes):
    # Coordinates are a post-processing reference, never a metric for the edges.
    base=g[:,0];d=(g-base[:,None]+1)%sizes-1
    assert (d.max(1)-d.min(1)==1).all()
    origin=(base+d.min(1))%sizes
    return origin,d
def shear(p,v,L,sizes):
    # Independent readout from spatial leaf edges.
    u,w=np.array(list(combinations(range(5),2))).T
    a=v[:,u].ravel();b=v[:,w].ravel()
    use=(p[a,2]==p[b,2])&(p[a,3]==p[b,3])
    edges=np.unique(np.sort(np.c_[a[use],b[use]],1),axis=0)
    a,b=edges.T
    d=(p[b]-p[a]+1)%sizes-1
    xy=d[:,0]*d[:,1];assert len(a)==3*len(p) and (abs(xy)==1).sum()==len(p)
    bins=p[a,2]*L+p[a,3]
    assert (np.bincount(bins,weights=abs(xy))==sizes[0]*sizes[1]).all()
    return -np.bincount(bins,weights=xy).reshape(L,L)/(np.sqrt(2)*np.prod(sizes[:2]))
@lru_cache(None)
def axes(k,key):
    # Intrinsic orthonormal frame. Projected x,y gradients are symmetrically orthogonalized.
    X=simplex(k)[0]
    G=np.linalg.solve(X[1:]-X[0],np.array(key).reshape(4,4))
    z=unit(G[1:,2])
    u,s,h=np.linalg.svd((np.eye(3)-np.outer(z,z))@G[1:,:2],full_matrices=False)
    R=la.block_diag(1.,np.column_stack([u@h,z]))
    assert min(s)>1e-9 and np.allclose(R.T@R,np.eye(4))
    return projected(X@R)
def read(p,V,L,c=3,validate=True,weight_rule=weight):
    sizes=np.array([c,c,L,L] if isinstance(c,int) else [*c,L,L])
    l,nt,v,order=index(V,p[:,3],L)
    if validate:neighbors(v,len(p))
    assert np.all(np.bincount(nt)[1:]==len(v)//4)
    w,vol=weight_rule(v,nt,len(p))
    h=shear(p,v,L,sizes)
    origin,d=marker(p[v],sizes)
    loc=origin[:,2]*L+origin[:,3]
    assert (np.bincount(loc)==24*sizes[0]*sizes[1]).all()
    assert np.array_equal(l,origin[:,3])
    code=(d[:,1:,:].reshape(len(v),16)+1)@(3**np.arange(16))
    val=np.empty((len(v),5))
    for j in np.unique(code):
        b=np.flatnonzero(code==j);r=b[0]
        k=nt[r]
        assert np.all(nt[b]==k)
        val[b]=w[b]@axes(k,tuple(d[r,1:].ravel()))
    total=np.bincount(loc,weights=vol)
    assert np.ptp(total)<1e-8
    B=np.array([np.bincount(loc,weights=col)/total for col in val.T]).reshape(5,L,L)
    return h,B,vol.sum()
def fit(h,B):
    L=len(h);k=2*np.pi/L
    x=k*(np.arange(L)+.5)
    s=np.sin(x);c=np.cos(x)
    def coeff(a,b):return 4*np.einsum('ijk,j,k->i',B,a,b)/L**2
    d=h-np.roll(h,-1,0)-np.roll(h,-1,1)+np.roll(np.roll(h,-1,0),-1,1)
    signal=coeff(s,s)
    inp=4*s@d@s/L**2
    ang=np.pi/4
    R=np.array([[np.cos(ang),-np.sin(ang),0.],[np.sin(ang),np.cos(ang),0.],[0.,0.,1.]])
    alt=R.T@(signal@Q.reshape(5,9)).reshape(3,3)@R
    assert np.allclose([signal[2],-signal[0]],np.einsum('ij,kij->k',alt,Q[[0,2]]))
    return dict(ss=signal,sc=coeff(s,c),cs=coeff(c,s),cc=coeff(c,c),
             inp=inp,gain=signal[0]/inp if abs(inp)>1e-10 else None,
             rms=np.sqrt((B**2).mean((1,2))),maxima=np.max(abs(B),axis=(1,2)))
def inputs(L):
    a=np.sign(np.cos(2*np.pi*np.arange(L)/L)).astype(int)
    y=np.ones_like(a)
    return dict(positive=np.outer(a,a),negative=-np.outer(a,a),uniform=np.outer(y,y),zonly=np.outer(a,y),tonly=np.outer(y,a))
def main():
    rows=[]
    for L in [6,10,14]:
        for name,g in inputs(L).items():
            guard.gate()
            p,v=mesh(L,g)
            h,B,vol=read(p,v,L)
            assert np.allclose(np.sqrt(2)*h,g)
            info=fit(h,B)
            rows.append(dict(L=L,name=name,count=len(v),volume=vol,fit=info,H=h,B=B))
            print(L,name,'ss',np.round(info['ss'],7),'gain',info['gain'],'mem',guard.mem(),flush=True)
    put(here/'fixed.json',rows)
if __name__=='__main__':
    job=guard.limit()
    main()
