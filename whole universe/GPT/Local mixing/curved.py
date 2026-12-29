from strict import *
def fit(stem):
    p,sg,f,G,H=mesh(stem);n=len(p);v=p.max()+1
    a=sg.sum(1)[:,1:].astype(float)
    a/=np.sqrt(-np.einsum('ni,nij,nj->n',a,G,a))[:,None]
    e,Q=np.linalg.eigh(H+a[:,:,None]*a[:,None,:])
    B=(Q[:,:,1:]*np.sqrt(e[:,None,1:])).transpose(0,2,1)
    L=np.concatenate((a[:,None,:],B),axis=1)
    L5=np.concatenate((-L.sum(axis=2,keepdims=True),L),axis=2)
    # t = sum_i (u_i+f_i) lambda_i + sum_{i<j} r_ij lambda_i lambda_j.
    # derivative at corner i replaces neighbouring u_j by u_j+r_ij.
    ed=sorted(set(tuple(sorted(uv)) for part in p for uv in C(part,2)))
    idx={uv:v+i for i,uv in enumerate(ed)}
    D=v+len(ed);z=np.zeros((n,5,5),int)
    for i,part in enumerate(p):
        for j,k in C(range(5),2):z[i,j,k]=z[i,k,j]=idx[tuple(sorted((part[j],part[k])))]
    i=np.arange(20*n).repeat(5)
    vals=np.broadcast_to(L5[:,None,:,:],(n,5,4,5)).ravel()
    j=np.broadcast_to(p[:,None,None,:],(n,5,4,5)).ravel()
    k=np.repeat(z,4,axis=1).ravel()
    A=sp.coo_matrix((np.tile(-vals,2),(np.tile(i,2),np.r_[j,k])),shape=(20*n,D)).tocsc()[:,1:]
    b=np.repeat(np.einsum('nij,nj->ni',L5,f),5,axis=0).ravel()
    A=sp.hstack((A,sp.csc_matrix(np.tile([1.,0,0,0],5*n)[:,None])),format='csc')
    P=sp.csc_matrix((D,D));c=np.zeros(D);c[-1]=-1.
    s=cb.DefaultSettings();s.verbose=False;s.max_threads=1;s.max_iter=180
    s.tol_gap_abs=1.e-12;s.tol_feas=1.e-12;s.static_regularization_constant=1.e-11
    cones=[cb.SecondOrderConeT(4) for i in range(n*5)]
    sol=cb.DefaultSolver(P,c,A,b,cones,s).solve()
    u=np.r_[0.,np.array(sol.x)[:D-1]]
    print(stem,sol.status,-sol.obj_val,-sol.obj_val_dual,flush=True)
    m=10**15
    phi=np.array([round(float(x)*m) for x in u],dtype=object)
    t=phi[p]+f.astype(object)*m
    M=2*G
    J=np.rint(np.linalg.inv(M)*np.linalg.det(M)[:,None,None]).astype(int).astype(object)
    assert np.array_equal(J@M.astype(int).astype(object),np.rint(np.linalg.det(M)).astype(int)[:,None,None]*np.eye(4,dtype=int))
    for i in range(5):
        l=t+phi[z[:,i,:]];g=l[:,1:]-l[:,0,None]
        sq=((g[:,None,:]@J)@g[:,:,None]).ravel()
        orient=(l[:,None,:]-l[:,:,None])[sg==1]
        if min(sq)<=0 or min(orient)<=0:return False
    with open(stem+'_quadratic.txt','x') as out:print(m,*phi,file=out)
    return True
if __name__=='__main__':
    for stem in sys.argv[1:]:print(fit(stem),flush=True)
