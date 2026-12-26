"""Boundary response of an outgoing layer. Hold all intrinsic birth data
fixed. Compare pinned exterior with freeing one, two or all old layers.
Use a full action derivative for every released edge, including exterior terms.
"""
from sew_moving import *
from sew_spacetime import spatial_masks
import sys
def allpost(a):
    mask=np.any(a.c>=2000,axis=1)
    ids=np.unique(a.at[mask])
    tri,inv=np.unique(a.inv.reshape(-1,10)[mask],return_inverse=True)
    return SimpleNamespace(a=a,at=a.at[mask],tf=a.tf[tri],inv=inv.ravel(),tri=tri,
                          targets=ids[a.inner[ids]],controls=ids[~a.interface[ids]])
def project(H,R,c,domain,label):
    rows=np.asarray(abs(H[domain][:,c]).sum(axis=1)).ravel()
    t=domain[(rows>1.e-10)|(np.linalg.norm(R[domain],axis=1)>1.e-10)]
    J=H[t][:,c].toarray()
    r=R[t]
    d,_,rank,sval=lstsq(J,-r,cond=1.e-9,lapack_driver='gelsd')
    residual=r+J@d
    print(label,'J',J.shape,'rank',rank,'smallest retained',sval[rank-1], 'largest excluded',sval[rank] if rank<len(sval) else None)
    print('residual norms',np.linalg.norm(residual,axis=0),'three singular values',svdvals(residual),
          'max abs dx',abs(d).max(axis=0),flush=True)
    return residual
def audit(height=1):
    a=Assembly(height);x=allpost(a)
    l=start(x,caps()[0][0]);g,H=local(x,l)
    R=np.column_stack([a.calc(start(x,z[0]))[1] for z in caps()])
    print('H',height,'static singular values all interior',svdvals(R[a.inner]),flush=True)
    # Controls at the outgoing side can only touch the post slab.
    assert np.max(abs(R[np.setdiff1d(np.flatnonzero(a.inner),x.targets)]))<1e-9
    v=np.zeros_like(l);v[x.controls]=np.sin(np.arange(len(x.controls))*.805)
    err=abs((a.calc(l+1e-6*v)[1]-a.calc(l-1e-6*v)[1])/2e-6-H@v).max()
    print('full outgoing Hessian check',err)
    assert err<1e-6
    y=prepare(a)
    project(H,R,y.controls,np.flatnonzero(a.interface),'birth only')
    project(H,R,y.controls,np.flatnonzero(a.inner&~a.interface),'interlayer only')
    fixed=project(H,R,y.controls,x.targets,'pocket only')
    assert svdvals(fixed)[-1]>.001
    from size_kernel import flat,insert
    f=flat(3);w=insert(f,f[0])
    reached=set(range(54,64))
    for k in range(1,4):
        reached|={d for i,_,j,_,_ in w for b,d in [(i,j),(j,i)] if b in reached}
        centers=[2040+i-54 if i>=54 else 2400+i for i in reached]
        moving=np.any(np.isin(a.c,centers),axis=1)
        subset=np.setdiff1d(np.unique(a.at[moving]),np.unique(a.at[~moving]))
        print('cells allowed',len(reached),flush=True)
        project(H,R,subset,x.targets,'neighbor shells '+str(k))
    project(H,R,x.controls,x.targets,'entire post-slice')
if __name__=='__main__':audit()
