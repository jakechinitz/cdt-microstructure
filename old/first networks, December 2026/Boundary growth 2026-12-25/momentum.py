"""Which averaging rule conserves what? Same tetrahedral signal mesh as the propagation test."""
from signal_mesh import mesh
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg
from itertools import combinations
import numpy as np,csv
def measure(m):
    G,off,normals,_=mesh(m,31,m//2)
    n=len(G)
    X=normals[np.searchsorted(off,np.arange(n),side='right')-1]
    a=0;b=np.argmin(X@X[a])
    ref=X[b]-X[a];p=-ref/np.linalg.norm(ref)
    I=np.repeat(np.arange(n),4);J=G.ravel();keep=I<J;I=I[keep];J=J[keep]
    rng=np.random.default_rng(217+m)
    src=np.zeros(n);src[a]=1;src[b]=-1
    average=np.bincount(J,weights=src[I],minlength=n)+np.bincount(I,weights=src[J],minlength=n)
    null=np.zeros(n)
    # equal-amplitude counterflow on a single four-port cell
    u=np.array([1.,-1.,0.,0.])
    S=np.ones((4,4))*.5-np.eye(4)
    assert np.linalg.norm(S@u)==np.linalg.norm(u) and np.sum(S@u)==np.sum(u)
    for tag,w in [('equal',np.ones(len(I))),('unequal',np.exp(rng.uniform(-1,1,len(I))))]:
        W=coo_matrix((np.r_[w,w],(np.r_[I,J],np.r_[J,I])),shape=(n,n)).tocsr()
        D=W@np.ones(n)
        from scipy.sparse import diags
        L=diags(D)-W
        f,info=cg(L,src,rtol=1e-11,maxiter=3000)
        assert info==0
        flow=w*(f[I]-f[J])
        assert np.linalg.norm(L@f-src)<1e-8
        stress=(X[J]-X[I]).T@(flow[:,None]*p)
        rel=np.linalg.norm(stress-np.outer(ref,p))/np.linalg.norm(ref)
        # a single input at the most imbalanced source
        c=np.argmax(abs(W@(1/D)-1))
        v=np.zeros(n);v[c]=1
        q=(W@v)/D
        yield [m,n,tag,np.linalg.norm(flow),np.max(abs(L@f-src)),rel,q.sum(),D@q/D[c],np.linalg.norm(q)/np.linalg.norm(v)]
def tetra():
    V=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    p=np.eye(4)
    out=.5-p
    assert np.allclose(out@V,-p@V)
    print('single incoming unit requires outgoing',out[0])
    for n in (2,4,8,16,32,64):
        P=np.random.default_rng(n).multinomial(n,[.25]*4,size=100000)/n
        print(n,'unbalanced if all must leave',np.mean(P.max(1)>.5))
if __name__=='__main__':
    with open('momentum.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m cells weights flux_norm max_divergence_error stress_relative_error impulse_out weighted_impulse norm_ratio'.split())
        for m in [7,9,13]:
            for row in measure(m):print(row,flush=True);w.writerow(row)
    tetra()
