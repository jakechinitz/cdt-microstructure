import numpy as np
from scipy.linalg import expm,svd,polar
k=.0459;H=.006;lam=3*k*H*H;dx=.2;L=np.arange(20,110,dx);n=len(L)
# kinetic term -p^2/(12 k L), symmetric ordering, on the grid (fourth-order-free: use fine second difference on half points)
def ham():
    g=1/(12*k*(L[:-1]+dx/2))/dx**2;T=np.zeros((n,n));i=np.arange(n-1);T[i,i]+=g;T[i+1,i+1]+=g;T[i,i+1]-=g;T[i+1,i]-=g;return -T+np.diag(lam*L**3)
Hop=ham();w,Q=np.linalg.eigh(Hop);dt=.5;A=(Q*np.exp(-1j*dt*w))@Q.T
L0=45.;p=-6*k*L0*H*L0;psi0=np.exp(-(L-L0)**2/4/2.2**2+1j*(p*(L-L0)+(-6*k*H)*((L-L0)**2*L0)));psi0/=np.linalg.norm(psi0)
def run(U,T=60):
    v=psi0.copy();ln=0.
    for _ in range(int(T/dt)):
        v=U@v;a=np.linalg.norm(v);ln+=np.log(a);v/=a
    q=abs(v)**2;m=q@L;return m,np.sqrt(q@(L-m)**2),ln
m0,s0,l0=run(A);print('Einstein size %.2f | no ways: mean size %.2f spread %.2f ln total %.1e'%(L0*np.exp(H*60),m0,s0,l0))
for s in (.03,.1,.3,1,3,10):
    d=np.exp(s*lam*L**3*dt/2);K=d[:,None]*A*d;o=[]
    for nm,U in (('raw',K),('local',K/d**2),('global',polar(K)[0])):
        m,sp,l=run(U);o.append('%s: size %.2f (%+.1f%%) ln total %+.2f'%(nm,m,100*(m/m0-1),l))
    print('ways factor %5.2f x volume price | '%s+' | '.join(o),flush=True)
