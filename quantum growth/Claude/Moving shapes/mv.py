import numpy as np,scipy.sparse as sp,time,sys
from scipy.sparse.linalg import eigsh
from scipy.optimize import least_squares
t0=time.time();j0=2.404826
def build(F,N):
    I=[];J=[];W=[];off=lambda n:2**n-1
    for n in range(N):
        w=np.arange(2**n)                                   # word bits, unit 0 = highest bit
        for p in range(n+1):                                # p units to the left of the gap
            hi=w>>(n-p);lo=w&((1<<(n-p))-1);L=(hi&1) if p else np.full(2**n,2);Rr=(lo>>(n-p-1)) if p<n else np.full(2**n,2)
            for x in (0,1): I.append(off(n)+w);J.append(off(n+1)+((((hi<<1)|x)<<(n-p))|lo));W.append(F[L,x,Rr])
    M=2**(N+1)-1;A=sp.csr_matrix((np.concatenate(W),(np.concatenate(I),np.concatenate(J))),shape=(M,M));A.sum_duplicates()
    return A,np.concatenate([np.full(2**n,n+1.) for n in range(N+1)])
def top(A,V,m,k=1):
    s=1/np.sqrt(V[:m]);B=sp.diags(s)@A[:m,:m]@sp.diags(s);B=(B+B.T).tocsr();e=eigsh(B,k=k,which='LA',tol=1e-9,ncv=max(30,3*k),return_eigenvectors=False);return np.sort(e)[::-1]
def fit(Ns,th): r=least_squares(lambda x:[(x[0]-x[1]*(j0/(N+x[2]))**2-t)*1e3 for N,t in zip(Ns,th)],[th[-1]+.03,th[-1]/2,1.5]);return r.x
Ns=[7,8,9,10,11,12,13,15,17]
def go(nm,F,show=True):
    A,V=build(F,17);th=[top(A,V,2**(N+1)-1)[0] for N in Ns];e,k,c=fit(Ns[:7],th[:7]);pr=e-k*(j0/(17+c))**2;e2,k2,c2=fit(Ns[3:],th[3:]);lev=top(A,V,2**16-1,5)
    n=12;s=np.asarray(A[2**n-1:2**(n+1)-1].sum(1)).ravel();sc=s.std()/s.mean();err=(th[-1]-pr)/(e2-th[-1])
    if show: print('%-14s edge %.4f kappa/(edge/2) %.3f | theta(17) %.5f predicted %.5f, miss %.1f%% of distance | scatter %.2f | levels below edge x (N+c)^2 / kappa, sqrt: %s  %.0fs'%(nm,e2,k2/(e2/2),th[-1],pr,100*err,sc,np.round(np.sqrt((e2-lev)/k2)*(15+c2),2).tolist(),time.time()-t0),flush=True)
    return e2,k2/(e2/2),err
if __name__=='__main__':
    go('even',np.ones((3,2,3)))
    m=np.array([1.,3.,1.]);R=.9906;F=np.zeros((3,2,3))
    for l in range(3):
        for x in range(2):
            for r in range(3): F[l,x,r]=m[l]*(R if x else 1)
    go('places',F)
    rng=np.random.default_rng(5)
    for d in (.3,.6):
        for s in range(3): go('loc d%.1f #%d'%(d,s),1+d*rng.uniform(-1,1,(3,2,3)))
