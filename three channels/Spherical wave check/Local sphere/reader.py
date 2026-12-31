"""Reads anonymous geometries with marked axes. No source locations or diagonal signs."""
import sys
from pathlib import Path
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent))
from noise import *
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve

def port(T,fixed,volts,n,volume):
    """Dirichlet-to-Neumann response for two loads, raw common normalization."""
    a,b=np.triu_indices(4,1)
    u=T[:,a].ravel();v=T[:,b].ravel()
    W=coo_matrix((np.ones(len(u)),(u,v)),shape=(n,n)).tocsr()
    W=W+W.T
    if not volume:W.data[:]=1
    K=diags(W.sum(1).A1)-W
    free=~fixed
    y=np.zeros((n,2));y[fixed]=volts
    y[free]=spsolve(K[free][:,free].tocsc(),W[free][:,fixed]@volts)
    J=K@y
    assert abs(J[free]).max()<1e-7
    R=volts.T@J[fixed]
    assert np.allclose(R,R.T)
    return [R[0,0]-R[1,1],2*R[0,1],R.trace()]
def read_ports(l,nt,v,t,layers,mask,x):
    rows=[]
    for k in layers:
        ids=np.flatnonzero(t==k);fix=mask[ids]
        T=np.searchsorted(ids,v[(nt==4)&(l==k),:4])
        assert np.array_equal(np.unique(T),np.arange(len(ids)))
        rows.append([port(T,fix,x[ids[fix],:2],len(ids),q) for q in [True,False]])
    return np.array(rows)

def magnet(l,nt,v,t,ls,x):
    # Limit deficit inventory to the 7 slabs that contain the spatial tets.
    # Every mixed triangle belongs to one slab. Purely spatial triangles
    # have exactly zero magnetic projection in these simplex frames.
    valid=np.isin(l,np.r_[ls,(ls[0]-1)%40])
    q=l[valid];v=v[valid];nt=nt[valid]
    code=sortedkeys(v,tr,len(t))
    _,idx,num=np.unique(code.ravel(),return_inverse=True,return_counts=True)
    ang=np.stack([simplex(j)[1] for j in range(1,5)])
    deficit=2*np.pi-np.bincount(idx,weights=ang[nt-1].ravel())
    idx=idx.reshape(len(q),10)
    outputs=[]
    for j in (4,1):
        side=q if j==4 else (q+1)%40
        choose=(nt==j)&np.isin(side,ls)
        I=idx[choose];K=side[choose]
        X,alpha,vol,A=simplex(j)
        spatial=np.arange(4) if j==4 else np.arange(1,5)
        e,m,_=normals(X)
        assert (num[I[:,A>.5]]>=3).all()
        assert np.max(abs(m[A<.5]))<1e-10
        axes=X[spatial,1:]
        marks=x[v[choose][:,spatial]]
        grad=np.linalg.inv(axes[1:]-axes[0])@(marks[:,1:]-marks[:,:1])
        # Nearest transverse orthonormal pair, Z fixed first. No vertex
        # orientation order enters. Exclude singular marked probes.
        z=grad[:,:,2];nz=np.linalg.norm(z,axis=1);z=z/np.maximum(nz,1.e-14)[:,None]
        xy=grad[:,:,:2]
        xy=xy-z[:,:,None]*(z[:,None,:]@xy)
        u,s,h=np.linalg.svd(xy,full_matrices=False)
        ok=(nz>1e-10)&(s[:,1]>1e-10)
        F=np.concatenate((u@h,z[:,:,None]),axis=2)
        assert np.allclose((F[ok].transpose(0,2,1)@F[ok]),np.eye(3),atol=1e-7)
        # Recompute normals in displayed coordinates so reflections have the right sign.
        pts=np.empty((len(F),5,4))
        pts[:,:,0]=X[None,:,0];pts[:,:,1:]=X[:,1:]@F
        pts[~ok]=X
        P=projected(pts)
        assert np.max(abs(P[:,A<.5]))<1.e-10
        P[~ok]=0
        B=np.einsum('nhk,nh,dnh->dnk',P,A/num[I],np.stack([deficit[I],np.ones(I.shape)]))/vol
        coeff=np.sin(marks[:,:,2].mean(1))
        # Mixed time-space quadrature and no-z-derivative control.
        outputs.append([dict(n=int(sum(K==k)),valid=int(sum((K==k)&ok)),
            B=(B[:,K==k]*coeff[K==k][None,:,None]).mean(1),flat=B[:,K==k].mean(1)) for k in ls])
    return outputs

def one(path,marks):
    with np.load(path) as f:v=f['v']
    t=marks['t'];ls=marks['layers']
    l,nt,w,_=index(v,t,40)
    return dict(P=read_ports(l,nt,w,t,ls,marks['mask'],marks['x']),B=magnet(l,nt,w,t,ls,marks['x']))
def read_set(i,k):
    a=folder/f'copy_{i}_{k}'
    with np.load(a/'markers.npz') as m:marks=dict(m)
    out={}
    files=json.loads((a/'inputs.json').read_bytes())
    for f,digest in files.items():
        guard.gate()
        assert sha(a/f)==digest
        if f!='markers.npz':out[f]=one(a/f,marks)
    put(a/'anonymous.json',dict(output=out,script=sha(Path(__file__)),inputs=sha(a/'inputs.json')))
    print(i,k,guard.mem(),flush=True)
if __name__=='__main__':
    job=guard.limit()
    for k in times:
        for i in (0,1):
            a=folder/f'copy_{i}_{k}'
            if (a/'inputs.json').exists() and not (a/'anonymous.json').exists():read_set(i,k)
