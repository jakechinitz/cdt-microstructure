import numpy as np,time
from scipy.linalg import eigh_tridiagonal
t0=time.time();N=900;k=np.arange(N);d=abs(k[:,None]-k[None])
def flow(p,r,s,m=400):  # p' = 2 cos p + 2 r, complex; returns p and integral of 2 sin p
    h=s/m;f=lambda p:2*np.cos(p)+2*r;L=0
    for _ in range(m):
        a=f(p);b=f(p+h*a/2);c=f(p+h*b/2);e=f(p+h*c);q=p+h*(a+2*b+2*c+e)/6;w=lambda y:2*np.exp(1j*y).imag;L+=h/6*(w(p)+4*w(p+h*b/2)+w(q));p=q
    return p,L
for r in (.85,.97,1.):
    e,Q=eigh_tridiagonal(-2*r*k.astype(float),-(k[:-1]+1.));s=.1;U=(Q*np.exp(-1j*e*s))@Q.T
    for g in (1.,.998,.98,.8):
        x=np.exp(-(k-40.)**2/(4*8**2))*(-1.)**k;x/=np.linalg.norm(x);R=np.outer(x,x).astype(complex);G=g**d;K=-np.log(g)
        z=(R.diagonal(1)).sum();p=-1j*np.log(np.conj(z));p=p if p.imag>0 else np.conj(p);o=[(R.diagonal().real*np.log(k+.5)).sum()];th=[0.]
        T=18
        for t in range(T):
            R=U@R@U.conj().T;p,L=flow(p,r,s);th.append(th[-1]+L.real);R=R*G;p=p+1j*K;o.append((R.diagonal().real*np.log(k+.5)).sum())
        o=np.array(o)-o[0];top=R.diagonal().real[-60:].sum();D=K/s;late=2*abs(np.sqrt(1-(r+.5j*D)**2).real)-D;print('r %.2f gamma %.3f: ln growth at 0.6 1.2 1.8 measured %s theory %s | late rate, formula %.3f (no leak %.3f) | top %.0e %.0fs'%(r,g,np.round(o[[6,12,18]],3).tolist(),np.round(np.array(th)[[6,12,18]],3).tolist(),abs(late.real),2*np.sqrt(1-r*r),top,time.time()-t0),flush=True)
