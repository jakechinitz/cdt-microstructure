"""Exact pair time evolution of broad initial packets. g=1. The parity transform makes hopping positive."""
import numpy as np,csv,time
from scipy.sparse import coo_matrix,diags
from scipy.special import jv
from scipy.sparse.linalg import expm_multiply
def predict(r,t):
    return 1+2*np.sinh(np.sqrt(1-r*r)*t)**2/(1+r)
def build(N):
    n,y=np.tril_indices(N+1)
    x=n-y
    l=np.flatnonzero(n<N)
    i=np.tile(l,2);j=np.r_[l+n[l]+1,l+n[l]+2]
    k=1+np.r_[x[l],y[l]];v=np.r_[y[l],x[l]]
    w=2/3*(k+.5*np.minimum(k,v))
    A=coo_matrix((w,(i,j)),shape=(len(n),)*2).tocsr()
    A=A+A.T
    return n,x,y,A
def test(N,K,r,w):
    n,x,y,A=build(N); V=n+2.
    H=A-diags(2*r*V)
    psi=np.exp(-((x-K)**2+(y-K)**2)/(4*K**(2/3)))
    psi/=np.linalg.norm(psi)
    times=np.array([.5,1.,1.5,2.])
    radius=A@np.ones(len(n));lo=min(-2*r*V-radius);hi=max(-2*r*V+radius)
    scale=(hi-lo)*.501;c=(hi+lo)/2
    C=(H-diags(np.full(len(V),c)))/scale
    order=int(times[-1]*scale+15*np.cbrt(times[-1]*scale)+32)
    P=jv(np.arange(order+1)[:,None],scale*times)
    P[1:]*=2; P[1::4]*=-1; P[2::4]*=-1
    a=psi;b=C@a
    u=np.zeros((len(times),len(V)),complex)
    for j in range(order+1):
        if j>=2:a,b=b,2*(C@b)-a
        Y=u.imag if j%2 else u.real
        for p,val in enumerate(P[j]):
            if abs(val)>1.e-17:Y[p]+=val*(a if j==0 else b)
    if N<100:
        assert max(abs(expm_multiply(-2j*H,psi)-u[-1]*np.exp(-2j*c)))<1e-9
    z=abs(u)**2
    norm=abs(z.sum(1)-1)
    assert max(norm)<1e-9
    E=abs(np.sum(u.conj()*(H@u.T).T,axis=1)-psi@(H@psi))
    assert max(E)<1e-7
    for row in np.column_stack([times,(z@V)/((psi**2)@V),predict(r,times),z@abs(x-y)/(z@V),z[:,n>N-10].sum(1),norm,E]):
        w.writerow([N,K,r,*row])
    print(N,K,r,np.round((z@V)/((psi**2)@V),4),predict(r,2),z[-1,n>N-10].sum(),flush=True)
if __name__=='__main__':
    with open('seed.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('N K r t mean_ratio predicted relative_gap last10 normerr energyerr'.split())
        for N,K in [(80,4),(160,12),(240,24),(320,48),(448,48)]:
            for r in [.85,.99]:test(N,K,r,w);f.flush()
