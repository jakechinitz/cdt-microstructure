"""Conserved resolution on existing growth edges. No geometry selection by observed shapes."""
from fifth_reduce import earlier,here,root
from scipy.sparse import diags,csr_matrix,vstack
from scipy.sparse.linalg import eigsh
from numpy.linalg import norm
import numpy as np,csv
def incidence():
    F,A=earlier()
    for m in F:yield m
    blocks=[]
    for j in range(32):
        with np.load(root/('links%02d.npz'%j)) as d:
            blocks.append(csr_matrix((d['f'].astype(float),d['i'],d['p']),shape=(len(d['a']),len(A[-1]))))
    yield vstack(blocks,format='csr')
def lift(m,p):
    d=np.asarray(m.sum(0)).ravel()
    assert min(d)>0
    T=m@diags(1/d)
    new=T@p
    assert min(new)>0 and abs(new.sum()-1)<1e-11
    B=diags(1/np.sqrt(new))@T@diags(np.sqrt(p))
    return new,B
def main():
    p=np.ones(1)
    bank={'p10':p}
    rng=np.random.default_rng(482)
    with open(here/'backward_lift.csv','w',newline='') as f:
        wr=csv.writer(f);wr.writerow('N targets nonzeros forward reverse sigma2_sq gap max_lift_err'.split())
        for n,m in enumerate(incidence(),1):
            new,B=lift(m,p)
            q=np.sqrt(p);r=np.sqrt(new)
            ef=norm(B@q-r);er=norm(B.T@r-q)
            G=B.T@B
            if len(p)>2:
                ev=eigsh(G,k=3,which='LA',v0=rng.normal(size=len(p)),tol=1e-11,return_eigenvectors=False)
                top,second=ev[-1],ev[-2]
                assert abs(top-1)<1e-10
            else:second=0.
            # Shape response within the same size: R=I-B B^T, matrix-free.
            y=rng.normal(size=len(r));y=y/norm(y)
            assert y@(y-B@(B.T@y))>=-1e-12
            # intertwining: R_out B = B R_in, and R_out annihilates the homogeneous ket
            z=rng.normal(size=len(q)); z/=norm(z)
            bz=B@z
            assert norm(bz-B@(B.T@bz)-B@(z-B.T@bz))<1e-10
            residual=norm(r-B@(B.T@r))
            fwd=np.sqrt(n*(n+1))
            err=max(ef*fwd,er*fwd,residual*8/3/(n+1))
            print('source',10*n,'outputs',len(new),'links',B.nnz,'defects',ef,er,'next squared singular',second,'max error',err,flush=True)
            wr.writerow([10*n,len(new),B.nnz,ef,er,second,1-second,err])
            assert err<1e-10
            p=new;bank['p%d'%(10*(n+1))]=p
    np.savez_compressed(here/'backward_weights.npz',**bank)
if __name__=='__main__':main()
