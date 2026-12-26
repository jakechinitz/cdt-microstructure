"""Reconstruct every actual spatial tetrahedron from the evolving strip at N=896.
Also compare a sampled spatial first derivative with the solver. No averaging of angles."""
from strips import *
from angular_flow import energy
from wiring import grid,P
from itertools import combinations
def table(n,M):
    origin=np.indices((n,M,M),dtype=np.int32).reshape(3,-1).T
    p=np.array(P,dtype=int)
    bits=np.cumsum(np.eye(3,dtype=np.int32)[p],axis=1)
    bits=np.concatenate((np.zeros((6,1,3),dtype=int),bits),axis=1)
    points=origin[:,None,None,:]+bits[None,:,:,:]
    idx=np.ravel_multi_index(tuple(points.reshape(-1,3).T),(n,M,M),mode='wrap').reshape(-1,4)
    neighbors,colors=grid(n,M)
    # Each computed neighbor shares the claimed three vertices
    for j in range(4):
        s=idx[neighbors[:,j]]
        assert np.all((idx[:,:,None]==s[:,None,:]).sum(axis=(1,2))==3)
    pairs=list(combinations(range(4),2))
    e=np.sort(idx[:,pairs],axis=2).reshape(-1,2)
    edges,ind=np.unique(e,axis=0,return_inverse=True)
    i,j=np.array([list(set(range(4))-set(h)) for h in pairs]).T
    return bits,np.asarray(pairs),ind.ravel(),i,j,idx
def direct(y,dx,M,T):
    bits,pairs,ind,i,j,idx=T
    A,B,C=y;L=.5*(A+np.roll(A,-1))*dx
    # Coordinates are local to each box. Widths of its two shared faces
    # are node readings. All transverse processes are copies by symmetry.
    X=np.arange(len(A))[:,None,None]
    U=(X+bits[None,:,:,0])%len(A)
    positions=np.stack((L[X]*bits[None,:,:,0], B[U]*(bits[None,:,:,1]-.5),C[U]*(bits[None,:,:,2]-.5)),axis=-1)
    v=positions.reshape(-1,4,3)
    d=v[:,1:]-v[:,:1];det=np.abs(np.linalg.det(d))
    assert det.min()>0
    lengths=np.linalg.norm(v[:,pairs[:,0]]-v[:,pairs[:,1]],axis=2)
    N=np.vstack((-np.ones(3),np.eye(3)))
    G=N@np.linalg.inv(d@d.transpose(0,2,1))@N.T
    angle=np.arccos(-G[:,i,j]/np.sqrt(G[:,i,i]*G[:,j,j]))
    angles=np.repeat(angle.reshape(len(A),-1),M*M,axis=0).ravel()
    q=np.repeat(lengths.reshape(len(A),-1),M*M,axis=0).ravel()
    le=np.zeros(ind.max()+1);le[ind]=q
    match=max(abs(le[ind]-q))
    assert match<2e-13
    delta=2*np.pi-np.bincount(ind,angles)
    exact=np.dot(delta,le)/(M*M)
    total,grad=energy(A,B,C,dx)
    assert abs(exact-total)<1.e-9
    return dict(tets=len(idx),match=match,volume=det.sum()*M*M/6,
        lumpVolume=(A*B*C).sum()*dx*M*M,full=exact,solver=total,diff=abs(total-exact),worstAngle=max(abs(delta)))
if __name__=='__main__':
    n=896;dx=4/n
    T=table(n,4);rows=[]
    for mode in ('resolved','sharp'):
        band=np.load(here/'band896.npy')
        y=add(prep(n-band.sum(),dx),band,mode)
        t=0
        for end in (0,.05,.1,.2,.375,.5,.75,1.,1.5,2.,2.5,3.):
            y=evolve(y,t,end,dx,'angles',.32);t=end
            if t not in (0,.2,.5,1.,3.):continue
            X,s,Q=y[:3]
            vals=np.array([np.exp(X),dx*np.exp(s+Q),dx*np.exp(s-Q)])
            r=direct(vals,dx,4,T)
            print(mode,t,r['diff'],r['worstAngle'],r['volume']/r['lumpVolume']-1,flush=True)
            rows.append(dict(case=mode,t=t,**r))
    write(here/'direct_check.csv',rows)
