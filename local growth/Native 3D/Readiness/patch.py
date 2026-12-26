"""Physical copy and pure subdivision controls on the same four-port ball.
Extra assumptions on an irregular cell patch are described in RESULT.md."""
from crossing import *
from itertools import combinations
from collections import defaultdict
from native import PAIRS,check_ports
import argparse

def gram(q):
    m=np.empty(q.shape[:-1]+(3,3))
    for i in AX:m[...,i,i]=q[...,i]
    for j,(a,b) in enumerate(combinations(AX,2)):
        m[...,a,b]=m[...,b,a]=(q[...,a]+q[...,b]-q[...,3+j])/2
    return m

def geometry(q,p):
    h=gram(q)
    np.linalg.cholesky(h)
    v=np.sqrt(np.linalg.det(h))/6
    B=np.linalg.solve(h,gram(p))
    T=(trace(B@B)-trace(B)**2)/8
    shear=np.sqrt(np.maximum(0,(trace(B@B)-trace(B)**2/3)/4))
    U=BARY@np.linalg.inv(h)@BARY.T
    i,j=OPP
    theta=np.arccos(-U[...,i,j]/np.sqrt(U[...,i,i]*U[...,j,j]))
    return v,T,shear,theta

def test_ports(w,idx):
    adj,sign=w.ports()
    parent=w.cells[idx]
    colors=np.indices(w.shape).sum(axis=0).ravel()[parent]%4
    other=adj[idx].copy()
    order=np.r_[0,idx,np.arange(len(adj),len(adj)+14)]
    new=np.concatenate((adj.copy(),np.zeros((14,4),int)))
    side=np.r_[sign.copy(),np.zeros(14,int)]
    for mask in range(1,16):
        h=order[mask]
        side[h]=int(sign[idx])^((mask.bit_count()-1)%2)
        for i in range(4):
            c=colors[i]
            left=mask^(1<<i)
            if left:
                new[h,c]=order[left]
            else:
                new[h,c]=other[c]
                new[other[c],c]=h
    check_ports(new,side)
    # Recover the old web from the four exposed ports of the replacement.
    restored=new[:len(adj)].copy()
    for i in range(4):
        c=colors[i]
        h=new[order[1<<i],c]
        restored[idx,c]=h
        restored[h,c]=idx
    if not np.array_equal(restored,adj):raise AssertionError('inverse failed')
    return dict(cells_before=len(adj),cells_after=len(new),ports_checked=True,ports_recovered=True)

def patch(q,p,split):
    parent_v,parent_t,parent_s,parent_angles=geometry(q,p)
    G=gram(q)
    P=gram(p)
    old=np.vstack((np.zeros(3),np.eye(3)))
    alt=old.mean(axis=0)-.2*(old-old.mean(axis=0)) if split else old
    coords=np.vstack((old,alt))
    children=np.array([[i+4*((mask>>i)&1) for i in range(4)] for mask in range(1,16)])
    raw=np.sort(children[:,PAIRS],axis=-1)
    edges,ids=np.unique(raw.reshape(-1,2),axis=0,return_inverse=True)
    ids=ids.reshape(-1,6)
    d=coords[edges[:,0]]-coords[edges[:,1]]
    y=np.einsum('ei,ij,ej->e',d,G,d)
    u=np.einsum('ei,ij,ej->e',d,P,d)
    v,T,shear,angles=geometry(y[ids],u[ids])
    inner=edges[:,1]>=4
    # Compare edge angle sums to the untouched twin. The old outside wedges cancel.
    base=np.full(len(edges),2*np.pi)
    for m,pair in enumerate(PAIRS):
        k=np.flatnonzero((edges==pair).all(axis=1)).item()
        if abs(y[k]-q[m])+abs(u[k]-p[m])>1e-12:raise AssertionError('exterior changed')
        base[k]=parent_angles[m]
    dd=base-np.bincount(ids.ravel(),angles.ravel())
    R=np.bincount(edges.ravel(),np.repeat(np.sqrt(y)*dd/2,2),minlength=8)
    V=np.bincount(children.ravel(),np.repeat(v/4,4),minlength=8)
    kin=np.bincount(children.ravel(),np.repeat(T*v/4,4),minlength=8)
    excess=kin-R
    excess[:4]-=parent_t*parent_v/4
    err=abs(excess[4:]/V[4:])
    return dict(increase=(v.sum()-parent_v),volume_ratio=v.sum()/parent_v,
          inner_edges=int(inner.sum()),extra_deficit=abs(dd).max(),
          parent_kinetic=parent_t,parent_shear=parent_s,
          inner_R_over_V=R[4:]/V[4:],inner_kinetic=kin[4:]/V[4:],
          internal_balance=err.max(),all_vertex_integrated_change=abs(excess).max(),
          exterior_reconstructed=True)

def report(n,z):
    w=Fast(n,8)
    q=(w.edge_map(z[0])*w.dx**2).ravel()[w.ids]
    v=(w.edge_map(z[1])*w.dx**2).ravel()[w.ids]
    parent,T,s,theta=geometry(q,v)
    # Every internal edge joins a pair of colors and has four incident copies.
    # Every new vertex sees two such edges for each other color and 8 tetrahedra.
    jumps=np.sqrt(q)*(2*np.pi-4*theta)
    R=np.stack([jumps[:,[i in pair for pair in PAIRS]].sum(axis=1) for i in range(4)],axis=-1)
    rho=R/(2*parent[:,None])
    worst=np.max(abs(T[:,None]-rho),axis=1)
    idx=int(np.argmin(worst))
    concrete=patch(q[idx],v[idx],False)
    if abs(concrete['internal_balance']-worst[idx])>1.e-8:raise ValueError('direct check failed')
    control=patch(q[idx],v[idx],True)
    return dict(n=n,**test_ports(w,idx),index=idx,best=concrete,subdivision=control,
        no_addition=w.readings(*z,0),count_eligible=int(sum(worst<.001)),minimum=worst.min(),
        median=np.median(worst),maximum=worst.max(),max_original_shear=s.max(),
        least_required_peak_shear=np.sqrt(max(0.,2*(rho.max(axis=1).min()-.001))),
        minimum_fixed_shape_error_any_uniform_T=(np.ptp(rho,axis=1)/2).min())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('crossing',type=Path)
    opt=p.parse_args()
    out=output('patch')
    for n in (20,24):
        for j in (0,5):
            z=np.load(opt.crossing/f'n{n}_s4_j{j}.npy')
            r=report(n,z)
            write(out/f'n{n}_j{j}.json',r)
            print(n,j,r['minimum'],r['best']['volume_ratio'],r['subdivision']['all_vertex_integrated_change'],r['least_required_peak_shear'])
