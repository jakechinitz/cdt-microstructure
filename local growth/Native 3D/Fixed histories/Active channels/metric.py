"""Periodic affine twists with free periodic correctors, Euclidean scalar probe."""
from patches import *
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
def local():
    chart=np.column_stack([np.ones(4)/3,dirs])
    gram=chart@chart.T
    D=np.diff(np.eye(5),axis=0)
    K=D.T@np.linalg.inv(gram)@D
    assert np.allclose(K,.75*D.T@D+.375*np.outer(D.sum(0),D.sum(0)))
    J=np.zeros((10,10))
    for i,w in enumerate(picks):
        J[np.ix_(w,w)]+=K*(-1 if i<6 else 1)
    assert np.max(abs(J.sum(0)))<1e-11
    return J,tiles@chart
def geometry(L,T,seed,attempt,one=False):
    n=T*L**3
    t,xyz,q=schedule(L,T,seed,attempt,True)
    if one:t,xyz,q=np.array([0]),np.zeros((1,3),int),np.array([0])
    num=len(t)
    J,xx=local()
    ix=(t[:,None]+points.sum(-1))%T*L**3+flat(tiles[q,:,:3]+xyz[:,None,:],L)
    # Uniform lattice linear data have zero discrete divergence.
    # Each primitive edge occurs in 24 simplices, as does the long diagonal.
    offsets=np.vstack([basis,np.ones(4,int)])
    u=np.arange(n)
    loc=np.indices((L,)*3).reshape(3,-1).T
    z=flat(loc[:,None,:]+offsets[None,:,:3],L)
    adj=(u[:,None]//L**3+offsets.sum(1))%T*L**3+z[u%L**3]
    w=np.broadcast_to([18.,18.,18.,18.,9.],adj.shape).ravel()
    src=u.repeat(5)
    i,j=np.nonzero(abs(J)>1e-10)
    def joint(a,b,c,d):return np.concatenate([a.ravel(),b.ravel(),c.ravel(),d.ravel()])
    K=coo_matrix((joint(-w,-w,np.full(n,162.),np.tile(J[i,j],num)),(joint(src,adj,u,ix[:,i]),joint(adj,src,u,ix[:,j]))),shape=(n,n)).tocsr()
    assert np.max(abs(K@np.ones(n)))<1.e-9
    reg=np.column_stack([offsets.sum(1)/3,offsets@dirs])
    A=reg.T@np.diag([18]*4+[9])@reg*n
    assert np.allclose(A,24*n*np.eye(4))
    rhs=np.zeros((n,4))
    rhs[ix]=J@xx[q]
    A+=(xx[q].transpose(0,2,1)@J@xx[q]).sum(axis=0)
    corr=np.zeros_like(rhs)
    for j in range(4):
        b=rhs[:,j]-rhs[:,j].mean()
        sol,info=cg(K,b,rtol=1e-11,atol=1e-12)
        assert info==0
        corr[:,j]=sol-sol.mean()
    err=np.max(abs(K@corr-rhs))
    assert err<1e-8
    H=(A-rhs.T@corr)/(24*n+20*num)
    assert abs(H-H.T).max()<1e-10 and min(np.linalg.eigvalsh(H))>0
    ratio=H[1:,1:]/H[0,0]
    speeds=np.sqrt(np.linalg.eigvalsh(ratio))/3
    row=dict(L=L,T=T,seed=seed,attempt=attempt,moves=num,density=num/n,volume_ratio=1+20*num/(24*n),raw=np.sqrt(np.trace(A[1:,1:])/3/A[0,0])/3,mean=np.sqrt(np.trace(ratio)/3)/3,minimum=min(speeds),maximum=max(speeds),cross=np.linalg.norm(H[0,1:])/H[0,0],residual=err)
    row.update({f'H{i}{j}':H[i,j] for i in range(4) for j in range(4)})
    print(L,T,num,*[round(float(row[k]),8) for k in ['density','raw','mean','minimum','maximum','cross']],flush=True)
    return row
if __name__=='__main__':
    folder=outfolder('metric')
    print(folder)
    rows=[]
    for L in (4,6,8,10):
        T=4*L
        rows.extend([geometry(L,T,0,0),geometry(L,T,0,-0.,True)])
        for seed in (814,923,1017):
            for attempt in (.04,1):
                rows.append(geometry(L,T,seed,attempt))
    writecsv(folder/'comparison.csv',rows)
