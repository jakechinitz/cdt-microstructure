"""Signed real-time collective volume ladder. No fit, b(t), stochastic draws or empirical H(t)."""
from pathlib import Path
import numpy as np, csv
from scipy.linalg import eigh_tridiagonal

def fundamental(w2,t):
    if abs(w2)<1.e-13:return 1.,t,t*t/2
    r=np.sqrt(abs(w2))
    if w2>0:return np.cosh(r*t),np.sinh(r*t)/r,2*(np.sinh(.5*r*t)/r)**2
    return np.cos(r*t),np.sin(r*t)/r,2*(np.sin(.5*r*t)/r)**2

def run(N,g,l,times,starts,sign=1,edge=0.):
    n=np.arange(N,dtype=float)
    V=n+.5;d=l-2*g
    diag=d*V;diag[0]+=edge
    ev,U=eigh_tridiagonal(diag,sign*g*n[1:],lapack_driver="stevd")
    init=np.eye(N)[:,starts]
    spectral=U[starts,:].T
    for t in times:
        phase=np.exp(-1j*ev*t)
        evolved=U@(phase[:,None]*spectral)
        back=U@(np.conjugate(phase[:,None])*(U.T@evolved))
        for k,s in enumerate(starts):
            p=abs(evolved[:,k])**2
            var=p@V**2-(p@V)**2
            co,si,integ=fundamental(4*g*g-d*d,t)
            nb=2*g*g*integ
            pred=(s+.5)*(1+2*nb)
            tv=np.nan;varerr=np.nan
            if s==0:
                theory=(nb/(1+nb))**n/(1+nb)
                tv=.5*(abs(p-theory).sum()+max(0,1-theory.sum()))
                varerr=abs(var-nb*(1+nb))/max(1,nb*(1+nb))
            yield [N,g,l,sign,edge,s,t,p@V,pred,abs(p@V-pred)/pred,var,varerr,tv,p[-10:].sum(),abs(p.sum()-1),np.linalg.norm(back[:,k]-init[:,k]),p[0],p[1]]
def coherent():
    # Superpositions with the same populations and opposite phase gradients.
    N=2100;n=np.arange(N,dtype=float);V=n+.5
    l=.2;g=1.;d=l-2*g
    E,U=eigh_tridiagonal(d*V,n[1:],lapack_driver="stevd")
    for center in [60,150,350]:
        a=np.exp(-.25*((n-center)/np.sqrt(center))**2);a/=np.linalg.norm(a)
        x=V@(a*a);R=np.dot(n[1:]*a[1:],a[:-1])
        phi=np.arccos(-d*x/(2*g*R))
        for s in (1,-1):
            psi=a*np.exp(-1j*s*n*phi)
            proj=U.T@psi
            H0=abs(proj)**2@E
            Hsd=np.sqrt(abs(proj)**2@E**2-H0**2)
            speed=2*g*R*np.sin(s*phi)
            for t in [0.,.5,1.,1.5]:
                v=U@(np.exp(-1j*t*E)*proj)
                p=abs(v)**2
                c,f,I=fundamental(4*g*g-d*d,t)
                y=c*x+f*speed+I*d*H0
                yield [center,s,t,phi,H0,Hsd/(2*g*x),x,p@V,y,abs(p@V-y)/y,np.sqrt(p@V**2-(p@V)**2)/(p@V),p[-10:].sum()]
def save(name,header,items):
    with open(name,'x',newline='') as f:
        w=csv.writer(f);w.writerow(header.split());w.writerows(items)
if __name__=='__main__':
    def tests():
        for l in [-.2,0.,.2,1.,2.,4.,5.]:
            for sign in (1,-1):
                yield from run(600,1.,l,[.1,.6,1.,1.65],[0,1,3],sign)
        for N in (200,500,1200,2000):
            yield from run(N,1.,1.,[3.],[0])
        for edge in (-.5,.5):
            yield from run(600,1.,1.,[1.,1.65],[0],edge=edge)
    save('pair_evolution.csv','N g l sign edge start time mean theory relative_error variance variance_error TV last10 norm_error undo_error p0 p1',tests())
    save('pair_coherent.csv','center orientation time phase mean_energy scaled_energy_sd initial_mean final_mean theory relative_error cv last10',coherent())
