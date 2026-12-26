"""Auxiliary-time evolution on induced graphs, norm, clock obstruction and controls."""
from join_clock import *
from scipy.sparse.linalg import expm_multiply
def gen(rows,ns,a,cap,h,b,swap):
    n=20 if cap==20 else 174
    R={};J=defaultdict(Counter)
    for (k,i,_,_),(_,r) in zip([q for q in rows if q[0] in ('all','event') and q[1]<n],make(rows,'event',h,b,cap,ns,swap)):
        if k=='all':R[i]=r
        else:J[i].update(r)
    def dense(M):
        assert not any(j>=n for r in M.values() for j in r)
        P=np.array([[M[i].get(j,0) for j in range(n)] for i in range(n)],np.int64)
        return P,P/9.e6*np.sqrt(a[None,:n]/a[:n,None])
    W,H=dense(R);V,K=dense(J)
    assert (W*a[None,:n]==W.T*a[:n,None]).all()
    assert np.max(abs(H-H.T))<1.e-12
    return H,K
def evolution(H,n,times):
    e,U=linalg.eigh(H);f=U[0,:]
    psi=(np.exp(-1j*np.outer(times,e))*f)@U.T
    p=(abs(psi)**2)
    assert np.max(abs(p.sum(1)-1))<2e-11
    q=expm_multiply(1j*H*times[-1],psi[-1]);q[0]-=1
    assert np.linalg.norm(q)<1.e-10
    # Degenerate energy subspaces count together
    groups=np.split(np.arange(len(e)),np.where(np.diff(e)>1.e-9)[0]+1)
    mean=sum((U[:,ix]@f[ix])**2 for ix in groups)
    def report(x):
        return np.column_stack([x[:,n==i].sum(1) for i in (10,20,30)])
    return report(p),report(mean[None,:])[0],np.linalg.norm(q)
def run():
    rows,ns,a,cnt=build()
    times=np.array([0,.05,.2,.5,1.,2.])
    print('times',times,'P10 P20 P30')
    err=0
    for swap in [True,False]:
        for cap in [20,30]:
            for h,b in [(1,26893),(1,0),(-1,26893),(5,26893),(5,0)]:
                H,K=gen(rows,ns,a,cap,h,b,swap)
                p,r,res=evolution(H,ns[:len(H)],times);err=max(err,res)
                print('swap',swap,'cap',cap,'h',h/5,'beta',b/1.e5,'mean',np.round(r,8),'t=1',np.round(p[4],8))
                if swap and cap==30 and h==1:
                    print(np.round(p,9))
                if swap and h==1 and b:
                    print('top 2x2 H, event sum K',H[:2,:2],K[:2,:2])
                    T=(K+K.T)/2
                    print('seed to seed commutator', (H@K-K@H)[0,0], 'sym max from seed',max(abs((H@T-T@H)[0])),'H seed',np.linalg.norm(H[:,0]))
                    F=np.linalg.matrix_power(H,2)
                    # survival Taylor coefficients for the seed
                    print('t2,t4 seed',H[0,0]**2-F[0,0],(F@F)[0,0]/12-H[0,0]*(H@F)[0,0]/3+F[0,0]**2/4)
    print('max reversal residual',err)
if __name__=='__main__':run()
