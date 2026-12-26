"""Closed width-sector propagation with a midpoint kinetic weight."""
from predict import *
from scipy.linalg import eigh_tridiagonal
def solve(k0,eps,N,vac=3.,h=.85):
    k=np.arange(1,N+1,dtype=float);a=k/k0
    off=eps**2*k0**3/(12*(k[:-1]+.5))
    diag=vac*a**3-np.r_[0.,off]-np.r_[off,0.]
    e,Q=eigh_tridiagonal(diag,off)
    z=np.exp(-.25*((a-1)/.12)**2-2j*h*(a**3-1)/eps)
    z/=np.linalg.norm(z)
    c=Q.T@z
    times=np.arange(13)*.25
    x=(c*np.exp(-1j*times[:,None]*e/eps))@Q.T
    p=abs(x)**2
    assert np.max(abs(p.sum(axis=1)-1))<1.e-9
    size2=p@a**2;V=p@a**3
    v0=V[0];s0=size2[0]
    A=eps*k0/3
    bound2=s0+A*times
    boundV=v0+(s0+A*times)**1.5-s0**1.5+eps*times/36
    assert np.all(size2<=bound2+1e-10) and np.all(V<=boundV+1e-10)
    smooth=(np.cosh(times*1.5)+h*np.sinh(times*1.5))**(2/3)
    return dict(k0=k0,eps=eps,N=N,t=times.tolist(),smooth=smooth.tolist(),length=(V/v0).tolist(),
        ratio=(V/v0)**(1/3),bound=(boundV/v0)**(1/3),edge=p[:,-5:].sum(axis=1).max(),
        b2=bound2.tolist(),a2=size2.tolist())
if __name__=='__main__':
    o=out('width')
    for n in [16,32,64]:
        a=solve(n,.5,n*6);b=solve(n,.5,n*9)
        b['cutoff_error']=np.max(abs(a['ratio']-b['ratio']))
        b['ratio']=b['ratio'].tolist();b['bound']=b['bound'].tolist()
        b['volume_ratio']=b.pop('length')
        print(n,b['ratio'][::4],b['bound'][-1],b['edge'],b['cutoff_error'])
        save(o/f'n{n}.json',b)
