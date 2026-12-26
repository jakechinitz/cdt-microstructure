import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,sys,scipy.sparse as sp
from scipy.sparse.linalg import eigsh
fn=sys.argv[1];b=open(fn,'rb').read();N,m=np.frombuffer(b[:8],np.int32);X=np.frombuffer(b[8:8+32*N]).reshape(N,4);E=np.frombuffer(b[8+32*N:],np.int32).reshape(-1,2)
A=sp.coo_matrix((np.ones(2*len(E)),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(N,N)).tocsr();d=np.asarray(A.sum(1)).ravel();s=1/np.sqrt(d);W=sp.diags(s)@A@sp.diags(s)
n=int(sys.argv[2]);w,U=eigsh(W+sp.identity(N),k=n,which='LA',tol=1e-7);o=np.argsort(-w);w=w[o]-1;U=U[:,o];om=np.arccos(np.clip(w,-1,1))
fam=[(0,1),(1,5),(5,14),(14,30),(30,55)];ref=om[1:5].mean()
print('m %d cells %d speed %.3f steps a tick'%(m,N,ref/np.sqrt(3)*m/np.pi))
for l,(a,c) in enumerate(fam):
    if c>n or l==0:continue
    q=om[a:c];gap=(om[c]-om[c-1]) if c<n else np.nan
    print('  family %d (%d waves): pitch / round %.4f, spread %.2f%%, gap to next %.1f%%'%(l,c-a,q.mean()/ref/np.sqrt(l*(l+2)/3),100*q.std()/q.mean(),100*gap/q.mean()),end='')
    if len(sys.argv)>3:
        # round waves: polynomials of degree l on the sphere made orthogonal to lower ones; weight sqrt(d)
        import itertools
        P=lambda k:np.array([np.prod(X[:,list(t)],axis=1) if t else np.ones(N) for t in itertools.combinations_with_replacement(range(4),k)]).T
        low=np.hstack([P(k) for k in range(l) if (l-k)%2==0]) if l>1 else None
        Q=P(l)
        if low is not None:
            lo,_=np.linalg.qr(low);Q=Q-lo@(lo.T@Q)
        u,z,_=np.linalg.svd(Q*np.sqrt(d)[:,None],full_matrices=False);u=u[:,:(l+1)**2]
        print(', leak %.2f%%'%(100*(1-(np.linalg.norm(U[:,a:c].T@u)**2)/(l+1)**2)),end='')
    print()
