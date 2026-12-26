"""Free the outgoing pocket geometry, pinning the original exterior and
the intrinsic geometry at birth. Local Jacobian of the entire glued action.
"""
from sew_spacetime import Assembly, caps,np,pi
from scipy.sparse import coo_matrix,csr_matrix
from scipy.linalg import svdvals,lstsq
from types import SimpleNamespace
assert __debug__
def prepare(a):
    mask=np.any((a.c>=2040)&(a.c<2050),axis=1)
    ids=np.unique(a.at[mask])
    ext=np.intersect1d(ids,np.unique(a.at[~mask]))
    controls=np.setdiff1d(ids,ext)
    targets=ids[a.inner[ids]]
    assert len(controls)==599 and len(targets)==637
    # Record constant wedges from the unchanged exterior and from the cap.
    tri,inv=np.unique(a.inv.reshape(-1,10)[mask],return_inverse=True)
    return SimpleNamespace(a=a,at=a.at[mask],tf=a.tf[tri],inv=inv.ravel(),tri=tri,
                           targets=targets,controls=controls)
def angles(x,l,der=False):
    a,b=np.triu_indices(5,1)
    d=np.zeros((len(x.at),5,5))
    d[:,a,b]=d[:,b,a]=l[x.at]
    G=(d[:,:4,4,None]+d[:,None,4,:4]-d[:,:4,:4])/2
    np.linalg.cholesky(G)
    A=np.vstack([np.eye(4),-np.ones(4)])
    N=A@np.linalg.inv(G)@A.T
    norm=np.sqrt(np.diagonal(N,axis1=1,axis2=2))
    angle=np.arccos(-N[:,a,b]/(norm[:,a]*norm[:,b]))
    W=np.bincount(x.inv,weights=angle.ravel()/(2*pi))
    if not der:return W
    # Derivative of dihedral angle opposite edge ab w.r.t. squared length ij.
    R=N[:,a[:,None],a];S=N[:,a[:,None],b]
    T=N[:,b[:,None],a];U=N[:,b[:,None],b]
    num=(R*U+S*T)-N[:,a,b,None]*(R*S/N[:,a,a,None]+T*U/N[:,b,b,None])
    dadl=num/(2*norm[:,a,None]*norm[:,b,None]*np.sin(angle[:,:,None]))
    return W,dadl/(2*pi)
def simplematrix(row,col,val,shape):
    return coo_matrix((val.ravel(),(np.broadcast_to(row,val.shape).ravel(),np.broadcast_to(col,val.shape).ravel())),shape=shape).tocsr()
def local(x,l,der=True):
    if der:W,dadl=angles(x,l,True)
    else:W=angles(x,l,False)
    delta=x.base-W
    v=l[x.tf];p,q,r=v.T
    area=np.sqrt(4*p*q-(p+q-r)**2)/4
    B=(v.sum(axis=1,keepdims=True)-2*v)/(16*area[:,None])
    g=np.bincount(x.tf.ravel(),weights=(delta[:,None]*B).ravel(),minlength=len(l))
    if not der:return g
    rows=np.arange(len(area))[:,None]
    dA=simplematrix(rows,x.tf,B,(len(area),len(l)))
    dDef=simplematrix(x.inv.reshape(-1,10,1),x.at[:,None,:],-dadl,dA.shape)
    dd=(delta/area)[:,None,None]*((1-2*np.eye(3))/16-B[:,:,None]*B[:,None,:])
    H=dA.T@dDef+simplematrix(x.tf[:,:,None],x.tf[:,None,:],dd,(len(l),len(l)))
    return g,H
def start(x,s):
    a=x.a
    l=a.sq.copy();l[a.rad]=s
    val,g,turn=a.calc(l)
    x.base=turn[x.tri]+angles(x,l)
    x.other=g-local(x,l,False)
    assert abs(x.other[x.controls]).max()<1e-10
    return l
def run(x,s,tag,steps=0):
    l=start(x,s)
    c=x.controls;t=x.targets
    g,H=local(x,l)
    r=(g+x.other)[t]
    J=H[t][:,c].toarray()
    v=np.cos(np.arange(len(c)))
    e=np.zeros_like(l);e[c]=1e-6*v
    err=abs(((local(x,l+e,False)-local(x,l-e,False))/(2e-6))[t]-J@v).max()
    assert err<1e-7
    dx,_,rank,d=lstsq(J,-r,cond=1e-9)
    rem=r+J@dx
    print(tag,'J',J.shape,'rank',rank,'derivative error',err,'initial norm',np.linalg.norm(r),'minimum linearized norm',np.linalg.norm(rem),'max abs linear correction',abs(dx).max(),flush=True)
    if not steps:return
    # Damped Gauss-Newton. Retain only nondegenerate simplices and improving steps.
    damping=.1
    best=np.linalg.norm(r)
    for it in range(steps):
        if it:
            g,H=local(x,l); J=H[t][:,c].toarray()
            r=(g+x.other)[t]
        K=J.T@J
        rhs=-J.T@r
        for attempt in range(20):
            step=np.linalg.solve(K+damping*np.eye(len(c)),rhs)
            candidate=l.copy();candidate[c]+=step
            try:R=(local(x,candidate,False)+x.other)[t]
            except np.linalg.LinAlgError:
                damping*=4;continue
            if np.linalg.norm(R)<best:
                l=candidate
                best=np.linalg.norm(R)
                damping=max(damping*.5,1.e-12)
                break
            damping*=4
        else:break
        if it in (0,4,9,19,39,steps-1):print('step',it+1,best,abs(R).max(),'damping',damping,flush=True)
        if best<1.e-9:break
    _,full,_=x.a.calc(l)
    assert abs(np.linalg.norm(full[x.a.inner])-best)<1.e-8
    print('whole complex final norm',np.linalg.norm(full[x.a.inner]),'max',abs(full[x.a.inner]).max(),'control change max',abs(l[c]-x.a.sq[c]).max(),flush=True)
if __name__=='__main__':
    x=prepare(Assembly())
    for tag,z in zip('ABC',caps()):run(x,z[0],tag,30)
