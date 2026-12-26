"""Compare the weak constraint contributions seen by the unchanged surroundings."""
from switch import *
from pathlib import Path
folder=Path(__file__).resolve().parent
def fields(X,Q,P,dx):
    # Six independent boundary lapse probes and 18 shift probes on the coarse patch.
    arr=X[:,PAIRS]
    pairs,ids=np.unique(np.sort(arr,axis=2).reshape(-1,2),axis=0,return_inverse=True)
    ids=ids.reshape(-1,6)
    q=Q[:,arr[:,:,0],arr[:,:,1]]
    p=P[:,arr[:,:,0],arr[:,:,1]]
    v,T,s,angles=geometry(q,p)
    ell=np.sqrt(Q[:,pairs[:,0],pairs[:,1]])
    d=np.zeros_like(ell)
    for m,t in enumerate(ids):
        d[:,t]+=angles[:,m]
    inner=np.where(np.bincount(ids.ravel())==4)[0]
    d=np.pi-d;d[:,inner]+=np.pi
    A=np.zeros((len(Q),6))
    M=np.zeros((len(Q),6,3))
    for j,(a,b) in enumerate(pairs):
        A[:,a]-=.5*ell[:,j]*d[:,j]
        A[:,b]-=.5*ell[:,j]*d[:,j]
    for m,vertices in enumerate(X):
        # Coefficients of a test shift with affine components in a shared chart.
        from patch import gram
        J=(octa[vertices[1:]]-octa[vertices[0]])*dx
        inv=np.linalg.inv(J)
        B=J.T@np.linalg.solve(gram(q[:,m]),gram(p[:,m]))@inv.T/2
        stress=B-ext(trace(B))*EYE
        D=BARY@inv.T
        M[:,vertices,:]+=ext(v[:,m])*(D@stress)
        A[:,vertices]+=(v[:,m]*T[:,m])[:,None]/4
    return v.sum(axis=1),A,M

def measure_local(z,L):
    Q,P=read_fields(z,L)
    dx=L/z.shape[1]
    vol,A,M=fields(old,Q,P,dx)
    vol2,B,N=fields(new,Q,P,dx)
    et=(B-A)/vol[:,None]
    mt=(N-M)/ext(vol)
    check(np.max(abs(et.sum(axis=1)-(action(new,Q,P)[1]-action(old,Q,P)[1]-action(new,Q,P)[2]+action(old,Q,P)[2])/vol))<1e-9,'sum')
    check(np.max(abs(mt.sum(axis=1)))<1e-9,'translations')
    # Vary the only new internal squared length rate with fixed lengths and exterior.
    # The shift test depends linearly on it. Project out that single column.
    P2=P.copy()
    P2[:,2,3]+=dx*dx;P2[:,3,2]+=dx*dx
    col=(fields(new,Q,P2,dx)[2]-N)/ext(vol)
    correction=-np.sum(mt*col,axis=(1,2))/np.sum(col**2,axis=(1,2))
    err=np.linalg.norm((mt+ext(correction)*col).reshape(-1,18),axis=1)/np.sqrt(18)
    def stats(x):return [x.min(),np.median(x),x.max()]
    energy=abs(et).max(axis=1)
    momentum=abs(mt).max(axis=(1,2))
    return dict(count=len(vol),within_integral=int(sum(abs(et.sum(axis=1))<.001)),
                within_local=int(sum(np.maximum(momentum,energy)<.001)),energy=stats(energy),momentum=stats(momentum),
                best_rate_rms=stats(err),impossible_at_fixed_length=int(sum(err>.001)),
                net_momentum_max=abs(mt.sum(axis=1)).max())
if __name__=='__main__':
    out=folder/('flux_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    flat=np.broadcast_to(EYE,(4,4,4,3,3))
    z=np.stack([flat-.11,flat*.27-.05])
    print(measure_local(z,8))
    # Constant, anisotropic and constrained vacuum. K has rank one.
    z[1]=np.diag([.27,0.,0.])
    rec=measure_local(z,8)
    print(rec);write(out/'constant.json',rec)
    for n in (20,24):
        z=np.load(folder.parent/'Readiness'/'crossing_20261225_214437_058954'/f'n{n}_s4_j0.npy')
        rec=measure_local(z,8)
        print(n,rec);write(out/f'n{n}.json',rec)
