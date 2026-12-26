"""Homogeneous discrete response to the archived O.12 histories. Run from here, no external data."""
import csv, math
from pathlib import Path
import numpy as np
from numba import njit
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
path=Path('../Retention gate from feedback simulations 2026-10-31/frozen_likelihood')/'frozen_zre7.66.npy'
eta=.0298668443935
c0=5.3333/6.3333
a0=1/31
rad=2.4728e-5*(1+.2271*3.044)/(.022048709778654398*6.3333)
def early(f):
    # Velocity Verlet for the stored positive dust/radiation acceleration.
    V=1.e-18
    vel=3*math.sqrt(V+rad*V**(2/3))
    acc=lambda V:4.5+3*rad/V**(1/3)
    err=0.;n=0
    while V<a0**3:
        ds=min(f*V/vel,2*(a0**3-V)/(vel+math.sqrt(vel*vel+2*acc(V)*(a0**3-V))))
        v=vel+.5*ds*acc(V);V+=ds*v;vel=v+.5*ds*acc(V)
        err=max(err,abs(vel/(3*math.sqrt(V+rad*V**(2/3)))-1));n+=1
        if abs(V/a0**3-1)<1.e-13:break
    return vel,err,n
def reference(F):
    a=np.geomspace(a0,4,140001)
    val=np.interp(31-1/a,np.arange(len(F))*.01,F)
    loss=c0*(-np.expm1(-eta*val))
    vac=cumulative_trapezoid(1/a**3,loss,initial=0)
    H=np.sqrt((1-loss)/a**3+vac+rad/a**4)
    t=cumulative_trapezoid(1/(a*H),a,initial=0)
    return t,a,H,vac
@njit
def step(F,dt,end,feedback,vel):
    n=math.ceil(end/dt)+1
    rows=np.zeros((n,6))
    V=a0**3;v0=vel;acc=4.5+3*rad/a0
    P=Z=U=W=0.
    Vprev=V-v0*dt+.5*acc*dt**2
    released=vac=0.
    for i in range(n):
        a=V**(1./3.)
        k=max(0.,min(3000.,(31-1/a)*100))
        l=min(int(k),2999)
        Fr=F[l]+(k-l)*(F[l+1]-F[l])
        stock=c0*(-math.expm1(-eta*Fr))
        dL=(stock-released)*2/(V+Vprev)
        released=stock
        vac+=dL
        H=math.log(V/Vprev)/(3*dt)
        b=1.5*dt**2*(dL+feedback*6*H*vac*dt)
        B=b*V
        rows[i,0]=i*dt;rows[i,1]=a;rows[i,2]=H;rows[i,3]=vac;rows[i,4]=b;rows[i,5]=B
        # Dust is the inherited quadratic solution. New impulses have 3,3,7,9,12,... increments.
        acc=4.5+3*rad/a
        Vprev,V=V,V+v0*dt+.5*acc*dt**2+3*B+3*Z+W
        v0+=dt*.5*(acc+4.5+3*rad/V**(1./3))
        P,Z,U,W=P+B,Z+P+B,B,U
    return rows
if __name__=='__main__':
    F=np.load(path).mean(0)
    t,a,h,lam=reference(F);end=np.interp(3.,a,t)
    with open("radiation_check.csv","x",newline="") as f:
        w=csv.writer(f);w.writerow('frac_step early_steps max_H_error dt max_a_error a_end min_b'.split())
        for frac,dt in [(.04,.001),(.02,.0005),(.01,.00025),(.005,.000125),(.0025,.0000625)]:
            vel,err,n=early(frac)
            x=step(F,dt,end,1,vel)
            assert min(x[:,4])>=0 and np.all(np.diff(x[:,1])>0)
            line=[frac,n,err,dt,max(abs(x[:,1]/np.interp(x[:,0],t,a)-1)),x[-1,1],min(x[:,4])]
            w.writerow(line);print(line)
