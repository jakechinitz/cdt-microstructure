from independent import *
from clock_section import *
from itertools import permutations
def exact(stem,phi,scale):
    p,sg,f,G,H=mesh(stem)
    t=phi[p]+f.astype(object)*scale
    g=t[:,1:]-t[:,0,None]
    # 2G is integer. det(2G) is negative. Inverse proportional to -adj with positive scaling.
    M=2*G
    A=np.rint(np.linalg.inv(M)*np.linalg.det(M)[:,None,None]).astype(int).astype(object)
    assert np.array_equal(A@M.astype(int).astype(object),np.rint(np.linalg.det(M)).astype(int)[:,None,None]*np.eye(4,dtype=int))
    sq=((g[:,None,:]@A)@g[:,:,None]).ravel()
    arrow=(t[:,None,:]-t[:,:,None])[sg==1]
    if min(sq)<=0 or min(arrow)<=0:return False
    return True
def certify(stem,u):
    for m in [10**14,10**16,10**18]:
        phi=np.array([round(float(v)*m) for v in u],dtype=object)
        if exact(stem,phi,m):
            with open(stem+'_exact.txt','x') as out:
                print(m,*phi,file=out)
            return True
    return False
def solve_strict(stem):
    p,sg,f,G,H=mesh(stem);n=len(p);v=p.max()+1
    a=sg.sum(1)[:,1:].astype(float)
    a/=np.sqrt(-np.einsum('ni,nij,nj->n',a,G,a))[:,None]
    e,Q=np.linalg.eigh(H+a[:,:,None]*a[:,None,:])
    B=(Q[:,:,1:]*np.sqrt(e[:,None,1:])).transpose(0,2,1)
    L=np.concatenate((a[:,None,:],B),axis=1)
    L5=np.concatenate((-L.sum(axis=2,keepdims=True),L),axis=2)
    M=sp.coo_matrix((L5.ravel(),(np.arange(4*n).repeat(5),np.repeat(p,4,axis=0).ravel())),shape=(4*n,v)).tocsc()[:,1:]
    A=sp.hstack((-M,sp.csc_matrix(np.tile([1.,0,0,0],n)[:,None])),format='csc')
    b=np.einsum('nij,nj->ni',L5,f).ravel()
    P=sp.csc_matrix((v,v));c=np.zeros(v);c[-1]=-1.
    s=cb.DefaultSettings();s.verbose=False;s.max_threads=1;s.max_iter=250
    s.tol_gap_abs=1.e-14;s.tol_gap_rel=1.e-14;s.tol_feas=1.e-14
    s.static_regularization_constant=1.e-12
    cones=[cb.SecondOrderConeT(4) for i in range(n)]
    for ratio in [1.,100.,1.e4,1.e6]:
        sol=cb.DefaultSolver(P,c,A,b*ratio,cones,s).solve()
        u=np.r_[0.,np.array(sol.x)[:v-1]]/ratio
        t=u[p]+f;g=t[:,1:]-t[:,0,None]
        gap=(g*a).sum(1)-np.linalg.norm(np.einsum('nij,nj->ni',B,g),axis=1)
        print(stem,ratio,sol.status,gap.min(),-sol.obj_val_dual/ratio,flush=True)
        if certify(stem,u):return True
    return False
def check_one(stem):
    path=Path(stem+'_exact.txt')
    if path.exists():
        m,*u=map(int,path.read_text().split())
        return exact(stem,np.array(u,dtype=object),m)
    if Path(stem+'_time.npy').exists():
        p,sg,f,G,H=mesh(stem)
        u=np.zeros(p.max()+1);u[p]=np.load(stem+'_time.npy')-f
        if certify(stem,u):return True
    return solve_strict(stem)
if __name__=='__main__':
    for name in sys.argv[1:]:
        for r in csv.DictReader(open(name)):print(r['stem'],check_one(r['stem']),flush=True)
