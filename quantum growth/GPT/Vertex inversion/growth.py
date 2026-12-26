"""Illustrations in the earlier pair Hamiltonian. g_bare=1. All caps per pair."""
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import expm_multiply
def run(a,b,N,mode):
    n,y=np.tril_indices(N+1)
    x=n-y
    r=np.maximum(1,abs(x-y))
    V=2+n
    l=np.flatnonzero(n<N)
    i=np.tile(l,2); j=np.r_[l+n[l]+1,l+n[l]+2]
    h=np.r_[x[l],y[l]]; z=np.r_[y[l],x[l]]
    A=coo_matrix(((1.+h)*np.where(h<z,b,a),(i,j)),shape=(len(n),)*2).tocsr()
    A=A+A.T
    D=(a+b)*(V-1)-(b-a)*r
    assert np.allclose((A@np.ones(len(n)))[l],D[l])
    q=-1.98
    # Only for negative kinetic sign: off-diagonal sign changed by (-1)^V.
    # Use infinite graph diagonal even at cutoff.
    diag=q*V if mode=='original' else -D+.02*V-2
    H=-A+diags(diag)
    init=np.zeros(len(n));init[0]=1
    t=np.linspace(0,4,41)
    U=expm_multiply(-1j*H,init,start=0,stop=t[-1],num=len(t))
    p=abs(U)**2
    mean=p@V
    norm=abs(p.sum(1)-1)
    E=abs(np.sum(U.conj()*(H@U.T).T,axis=1)-diag[0])
    assert norm.max()<5e-11 and E.max()<5e-10
    cap=2+2*a/(-q-a-b) if mode=='original' and a+b<-q and b>=a else np.inf
    assert mean.max()<cap+1e-9
    sd=np.sqrt(np.maximum(0,p@(V**2)-mean**2))
    if a==1 and b==1:
        w=np.sqrt(4-q*q)
        theory=2*(1+(2*np.sinh(w*t/2)/w)**2)
        assert np.max(abs(mean[:21]-theory[:21]))<1e-6
    return np.column_stack([t,mean,sd,(p@r)/mean,(p@abs(x-y))/mean,p[:,n>N-8].sum(1),norm,E,np.full(len(t),cap)])
if __name__=='__main__':
    with open('loop.csv') as f: R=float(list(csv.DictReader(f))[-1]['ratio'])
    tests=[('unmodified',1.,1.,'original'),('side_loop',1.,R,'original'),
           ('accepted_norm',np.sqrt(.5),np.sqrt(.75),'original'),
           ('closed',.5,.75,'original'),('closed_repriced',.5,.75,'divergence'),
           ('closed_rescaled',.8,1.2,'original')]
    for N in (144,240):
        with Path(f'pair_{N}.csv').open('x',newline='') as f:
            w=csv.writer(f)
            w.writerow('test a b diagonal gt mean sd rough_per_V difference_per_V last8 norm_error energy_error cap'.split())
            for tag,a,b,mode in tests:
                out=run(a,b,N,mode)
                w.writerows([[tag,a,b,mode,*row] for row in out]);f.flush()
                print(N,tag,'gt=2',out[20,1],'gt=4',out[-1,1:6],'cap',out[-1,-1],flush=True)
