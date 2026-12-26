"""N.13 in dV. Units D=1. Finite-volume identities, clock evolution, and a refinement test."""
import numpy as np
from scipy.sparse import diags
from scipy.linalg import eigh_tridiagonal
from pathlib import Path
from numpy.linalg import norm
import csv
here=Path(__file__).resolve().parent
def stencil(n,v,L,c):
    x=np.arange(1,n+1,dtype=float)*v
    a=-2*x/v**2+c/x+L*x
    b=np.sqrt(x[1:]*x[:-1])/v**2
    return x,a,b
def apply(a,b,psi):
    y=a*psi
    y[:-1]+=b*psi[1:];y[1:]+=b*psi[:-1]
    return y
def accel(x,a,b,p):
    hp=apply(a,b,p)
    return 2*((hp.conj()@(x*hp))-(apply(a,b,hp).conj()@(x*p))).real
def study():
    L=.1
    with open(here/'weyl_refine.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('lambda v action_err old_action_err acceleration_err identity_err'.split())
        for lam in [0,51/32,5/2]:
            c=8*lam/3-17/4
            for v in [.5,.25,.125,.0625,.03125]:
                x,a,b=stencil(round(48/v),v,L,c)
                p=np.exp(-((x-20)/4)**2+0.25j*x);p/=norm(p)
                z=-(x-20)/8+0.25j
                truth=(x*(z**2-1/8)+z+(c-.25)/x+L*x)*p
                hp=apply(a,b,p);E=(p.conj()@hp).real;U=x@abs(p)**2
                acc=accel(x,a,b,p)
                # finite upper wall leaves a diagonal commutator defect at the top.
                k=x/v
                wall=2/v*k[-1]*(k[-1]+1)*abs(p[-1])**2
                delta=c/v*norm(np.diff(np.r_[0,p/np.sqrt(k),0]))**2-v*L*c*np.sum(abs(p)**2/k)-wall
                residual=acc-((4*L-v*v*L*L)*U+(v*v*L-2)*E+delta)
                vals=[lam,v,norm(hp-truth),norm(hp-c/x*p-truth),abs(acc-(4*L*U-2*E)),abs(residual)]
                assert abs(residual)<3e-5
                out.writerow(vals);print('refine',*np.round(vals,10))
    # Independent exact matrix check including both boundaries and arbitrary phases.
    rng=np.random.default_rng(548)
    for c in [0,29/12,-17/4]:
        for n in [2,7,61]:
            v=.8;x,a,b=stencil(n,v,L,c);k=x/v
            p=rng.normal(size=n)+1j*rng.normal(size=n);p/=norm(p)
            U=x@abs(p)**2;E=(p.conj()@apply(a,b,p)).real
            wall=2/v*k[-1]*(k[-1]+1)*abs(p[-1])**2
            delta=c/v*norm(np.diff(np.r_[0,p/np.sqrt(k),0]))**2-v*L*c*np.sum(abs(p)**2/k)-wall
            assert abs(accel(x,a,b,p)-((4*L-v*v*L*L)*U+(v*v*L-2)*E+delta))<2e-9
def evolve():
    t=np.linspace(0,4,81);L=.1
    rows=[]
    for n in [1280,2560]:
        for lam in [0,51/32,27/16,5/2]:
            c=8*lam/3-17/4
            x,a,b=stencil(n,1,L,c)
            vals,U=eigh_tridiagonal(a,b)
            z=U@(U[0,:,None]*np.exp(-1j*vals[:,None]*t[None,:]))
            P=abs(z)**2;V=x@P
            assert abs(P.sum(0)-1).max()<1e-10
            if c==0:
                om=np.sqrt(4*L-L*L)
                assert max(abs(V-(1+8*np.sinh(om*t/2)**2/om**2)))<1e-3
            print('seed',n,lam,'energy',a[0],'V2,4',V[40::40],'P1(4)',P[0,-1],'max tail',P[-10:].sum(0).max())
            rows.extend(zip([n]*len(t),[lam]*len(t),t,V,P[0],P[-10:].sum(0)))
    np.savetxt(here/'weyl_seed.csv',rows,delimiter=',',header='cap,lambda,t,V,P1,last10',comments='')
if __name__=='__main__':study();evolve()
