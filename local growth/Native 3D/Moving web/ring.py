"""Finite neighborhood test with unchanged exterior. Adjust only inner rates."""
from flux import *
from patch import gram
from scipy.sparse import coo_matrix, vstack
from scipy.sparse.linalg import lsmr
from scipy.linalg import solve
from itertools import permutations
centers=[(0,0,0),(3,8,2),(7,4,10),(12,15,11)]

def build(r,swap):
    # Rectangular cut enclosing both octahedral diagonals, padded by r all around.
    lower=np.array([-r,-r,-1-r])
    size=np.array([1+2*r,1+2*r,2+2*r])
    points=np.indices(size+1).reshape(3,-1).T+lower
    def ids(a):return np.ravel_multi_index(tuple(np.moveaxis(a-lower,-1,0)),size+1)
    origins=np.indices(size).reshape(3,-1).T+lower
    chunks=[]
    for p in permutations(range(3)):
        v=np.vstack([np.zeros((1,3),int),np.eye(3,dtype=int)[list(p)].cumsum(0)])
        chunks.append(ids(origins[:,None,:]+v))
    t=np.concatenate(chunks)
    ix={tuple(sorted(x)):i for i,x in enumerate(t)}
    where=[ix[tuple(sorted(x))] for x in ids(octa[old])]
    if swap:t[where]=ids(octa[new])
    edges,idx=np.unique(np.sort(t[:,PAIRS],axis=2).reshape(-1,2),axis=0,return_inverse=True)
    coords=points[edges]
    boundary=np.any((coords[:,0]==coords[:,1])&((coords[:,0]==lower)|(coords[:,0]==size+lower)),axis=1)
    return points,t,edges,idx.reshape(-1,6),boundary,where

def assemble(r,z,center,swap,L=8.,vac=0.):
    points,t,edges,idx,boundary,where=build(r,swap)
    n=z.shape[1];dx=L/n
    local=z[(slice(None),)+tuple((points+center).T%n)]
    vec=(points[edges[:,1]]-points[edges[:,0]])*dx
    qp=np.einsum('ei,seij,ej->se',vec,.5*(local[:,edges[:,0]]+local[:,edges[:,1]]),vec)
    q,p=qp
    v,T,s,angles=geometry(q[idx],p[idx])
    H=gram(q[idx])
    G=np.linalg.inv(H)
    J=(points[t[:,1:]]-points[t[:,0,None]])*dx
    U=J.swapaxes(1,2)
    inv=np.linalg.inv(U)
    D=BARY@inv
    # Momentum map linear in p, assigned to shift coefficients at each site.
    B=U[:,None]@G[:,None]@gram(np.eye(6))@inv[:,None]/2
    force=ext(v[:,None])*(D[:,None]@(B-ext(trace(B))*EYE))
    m=3*t[:,None,:,None]+np.arange(3)
    col=idx[:,:,None,None]
    def sparse(a,i,j,shape):
        return coo_matrix((a.ravel(),(np.broadcast_to(i,a.shape).ravel(),np.broadcast_to(j,a.shape).ravel())),shape=shape).tocsr()
    N=len(points)
    M=sparse(force,m,col,(3*N,len(edges)))
    excess=np.where(boundary,np.pi,2*np.pi)-np.bincount(idx.ravel(),angles.ravel())
    R=np.bincount(edges.ravel(),np.repeat(excess*np.sqrt(q)*.5,2),minlength=N)
    mass=sparse(np.broadcast_to(v[:,None]/4,t.shape),t,np.arange(len(t))[:,None],(N,len(t)))
    K=G[:,None]@gram(np.eye(6))
    Hpp=(np.einsum('teij,tfji->tef',K,K)-trace(K)[:,:,None]*trace(K)[:,None,:])/8
    def energy(u,deriv=False):
        w=u[idx]
        temp=np.einsum('tij,tj->ti',Hpp,w)
        ans=mass@(np.sum(temp*w,axis=1)+vac)-R
        if not deriv:return ans
        return ans,mass@sparse(2*temp,np.arange(len(t))[:,None],idx,(len(t),len(edges)))
    return dict(vol=v[where].sum(),energy=energy,M=M,p=p,q=q,bdy=boundary,edges=edges,sites=N,cells=len(t))

def test(r,z,center):
    a=assemble(r,z,center,False);b=assemble(r,z,center,True)
    ref=a['energy'](a['p']);mom=a['M']@a['p']
    scale=a['vol']
    x=b['p'].copy();inner=~b['bdy']
    unit=b['q'][inner]
    mat=b['M'][:,inner].multiply(unit).tocsr()/scale
    report=[]
    for j in range(7):
        E,d=b['energy'](x,True)
        f=(E-ref)/scale
        m=(b['M']@x-mom)/scale
        err=max(abs(f).max(),abs(m).max())
        report.append(dict(energy=abs(f).max(),momentum=abs(m).max(),maxratecorrection=abs((x-b['p'])[inner]/unit).max()))
        if err<1e-6:break
        C=vstack((mat,d[:,inner].multiply(unit)/scale),format='csr')
        target=-np.r_[m,f]
        step=lsmr(C,target,damp=0.0005,atol=1e-10,btol=1e-10,maxiter=700)[0]
        x[inner]+=unit*step
    check(np.array_equal(x[~inner],b['p'][~inner]),'outside motion')
    check(np.array_equal(a['edges'][a['bdy']],b['edges'][b['bdy']]),'outside faces')
    return dict(n=z.shape[1],center=center,padding=r,unknowns=mat.shape[1],sites=a['sites'],tetrahedra=a['cells'],
        initial=report[0],final=report[-1],iterations=report,volume_change=b['vol']/a['vol']-1)
if __name__=='__main__':
    out=folder/('ring_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    for n in (24,20):
        z=np.load(folder.parent/'Readiness'/'crossing_20261225_214437_058954'/f'n{n}_s4_j0.npy')
        for j,center in enumerate(centers):
            for r in (1,2):
                rep=test(r,z,center)
                print(n,j,r,rep['unknowns'],rep['initial'],rep['final'],flush=True)
                write(out/f'n{n}_{j}_r{r}.json',rep)
