from rig import *
import scipy.sparse as sp
import scipy.sparse.linalg as sl
from itertools import combinations
def tid(v,time,K):
    h,m,x=v
    t=(m[:,1]*time)%K
    l,nt,p,_=index(x[:,1:6],t,K)
    return m[:,0],t,p,l,nt
def table(c,n):
    z=np.sort(c,axis=1)
    return z[:,0]*n+z[:,1]
def unique_simplices(q,size,n):
    codes=[]
    for subset in combinations(range(q.shape[1]),size):
        a=q[:,subset]
        key=a[:,0].copy()
        for i in range(1,size):key=key*n+a[:,i]
        codes.append(key)
    s,count=np.unique(np.concatenate(codes),return_counts=True)
    return np.array(np.unravel_index(s,(n,)*size)).T,count
def boundary(E,ids,coords,sizes):
    a,b=coords[ids[E]].transpose(1,0,2)[:,:,:3]
    return -np.rint((b-a)/sizes).astype(int)
def propagate(F,n,t,k,oldE,omega,flip=False):
    F=np.sort(F,axis=1)
    T,_=unique_simplices(F,3,n)
    U,_=unique_simplices(F,2,n)
    codes=U[:,0]*n+U[:,1]
    tri=np.searchsorted(codes,T[:,[0,1,0]]*n+T[:,[1,2,2]])
    D=sp.csr_matrix((np.tile([1.,1.,-1.],len(T)),tri.ravel(),3*np.arange(len(T)+1)),shape=(len(T),len(U)))
    i0=np.searchsorted(codes,oldE[:,0]*n+oldE[:,1])
    assert np.array_equal(U[i0],oldE)
    lo=(t[U]==k)
    top=np.all(~lo,axis=1);side=(lo.sum(1)==1)
    x=U[side];nc=(t[x[:,1]]!=k)
    end=np.where(nc,x[:,1],x[:,0])
    _,choose=np.unique(end[::-1] if flip else end,return_index=True)
    if flip:choose=len(end)-1-choose
    assert len(choose)==sum(t==k+1)
    known=np.zeros(len(U),bool);known[i0]=True
    known[np.flatnonzero(side)[choose]]=True
    W=np.zeros((len(U),3),dtype=np.int64);W[i0]=omega
    # Fill forced entries by triangle closure before a sparse solve on any remainder.
    while not known.all():
        a=~known[tri];ix=a.sum(1)==1
        if not ix.any():break
        j=a[ix].argmax(1)
        d=tri[ix]
        rhs=W[d[:,0]]+W[d[:,1]]-W[d[:,2]]
        out=d[np.arange(len(d)),j]
        W[out]=np.where((j==2)[:,None],rhs,-rhs)
        known[out]=True
    if not known.all():
        A=D[:,~known];b=-(D@W)
        W[~known]=np.rint(sl.spsolve((A.T@A).tocsc(),A.T@b)).astype(int)
    assert np.max(abs(D@W))==0
    return U[top],W[top],x,W[side],np.where(nc,1,-1)
def harmonic(V,E,W,n):
    q=np.sort(V,axis=1)
    pairs=np.array(list(combinations(range(4),2)))
    codes=q[:,pairs[:,0]]*n+q[:,pairs[:,1]]
    e=E[:,0]*n+E[:,1];links=np.searchsorted(e,codes)
    assert np.array_equal(e[links],codes) and len(np.unique(links))==len(E)
    weight=np.bincount(links.ravel())
    nodes=np.unique(q)
    d=np.searchsorted(nodes,E)
    B=sp.csr_matrix((np.tile([-1.,1.],len(E)),d.ravel(),np.arange(len(E)+1)*2),shape=(len(E),len(nodes)))[:,1:]
    M=B.T@sp.diags(weight)
    f=sl.spsolve((M@B).tocsc(),-(M@W))
    u=np.zeros((n,3));u[nodes[1:]]=f
    g=W+B@f
    assert np.max(abs(M@g))<1e-7
    G=g[links]
    z=u[q[:,0],2]+G[:,:3,2].sum(1)/4
    xy=dot(G[:,:,0],G[:,:,1])
    den=np.sqrt((G[:,:,0]**2).sum()*(G[:,:,1]**2).sum())
    return u,z,xy,den
def profile(data,coords,way=1,flip=False):
    K=data[0][0];ids,t,p,l,nt=tid(data,way,K);n=len(ids)
    sizes=coords[:,:3].max(0)+1
    readings=[]
    for k in range(K//2+1):
        V=p[(nt==4)&(l==k),:4]
        if k==0:
            E,_=unique_simplices(np.sort(V,axis=1),2,n)
            W=boundary(E,ids,coords,sizes)
        else:
            E,W,x,w,s=propagate(p[l==k-1],n,t,k-1,E,W,flip)
        U,z,a,d=harmonic(V,E,W,n)
        if k==0:
            nodes=t==0
            offset=np.mean(coords[ids[nodes],2]/sizes[2]-U[nodes,2])
            rho=1.
        else:
            top=np.where(s>0,x[:,1],x[:,0]);bot=np.where(s>0,x[:,0],x[:,1])
            dw=w[:,2]*s+U[top,2]-last[bot,2]
            offset=-np.mean(dw)
            rho=abs(np.exp(2j*np.pi*dw).mean())
        U[:,2]+=offset;last=U
        phi=np.exp(2j*np.pi*(z+offset))
        h=2*((a-a.mean())@phi)/d
        readings.append([h.real,h.imag,rho,abs(phi.mean()),a.sum()/d])
    return np.array(readings)
def both(data,p,flip=False):
    return np.array([profile(data,p,way,flip) for way in (1,-1)])
def perm(data):
    h,a,b=data;r=np.random.default_rng(847)
    f=r.permutation(len(a));v=a.copy();v[f]=a
    q=b.copy();q[:,1:6]=f[b[:,1:6]]
    return h,v,q
def validate():
    res={}
    for key,src,bulk,m in [('plus',2,1,1),('minus',-2,-1,1),('zero',0,0,1),('constant',2,1,0)]:
        d,p=start(src,bulk,mode=m)
        z=both(d,p)
        err=abs(z-both(perm(d),p,True)).max()
        print(key,z[:,:,:2].round(5),err,flush=True)
        assert err<1e-8
        res[key]=z
    assert abs(res['constant'][:,:,:2]).max()<1e-8 and abs(res['zero'][:,:,:2]).max()<1e-8
    assert np.min(la.norm(res['plus'][:,:,:2]-res['minus'][:,:,:2],axis=2))>.01
    put(base/'calibration.json',res)
if __name__=='__main__':
    job=guard.limit()
    validate()
