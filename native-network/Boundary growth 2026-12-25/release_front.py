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
def reference(F):
    a=np.geomspace(a0,4,140001)
    val=np.interp(31-1/a,np.arange(len(F))*.01,F)
    loss=c0*(-np.expm1(-eta*val))
    vac=cumulative_trapezoid(1/a**3,loss,initial=0)
    H=np.sqrt((1-loss)/a**3+vac)
    t=cumulative_trapezoid(1/(a*H),a,initial=0)
    return t,a,H,vac
@njit
def step(F,dt,end,feedback):
    n=math.ceil(end/dt)+1
    rows=np.zeros((n,6))
    V=a0**3;v0=3*math.sqrt(V);acc=4.5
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
        Vprev,V=V,V+v0*dt+acc*(i+.5)*dt**2+3*B+3*Z+W
        P,Z,U,W=P+B,Z+P+B,B,U
    return rows
if __name__=='__main__':
    x=np.load(path,allow_pickle=False)
    assert x.shape==(6,3001) and np.all(np.diff(x,axis=1)>=0) and np.all(x[:,0]==0)
    grid=[(.001,1),(.0005,1),(.00025,1),(.000125,1),(.0000625,1),(.0000625,0)]
    with open('release_comparison.csv','x',newline='') as out,open('release_trace.csv','x',newline='') as trace:
        w=csv.writer(out);q=csv.writer(trace)
        w.writerow('kernel dt feedback rms_a max_a H_at_reference_today H_reference_today omegaVac_reference H_at_reference_end H_reference_end H_asymptotic_reference a_end'.split())
        q.writerow('dt feedback time a H L b B ref_a ref_H'.split())
        for name,F in [('mean',x.mean(0))]+[(str(i),f) for i,f in enumerate(x)]+[('off',x.mean(0)*0)]:
            t,a,h,V=reference(F)
            end=np.interp(3.,a,t);today=np.interp(1.,a,t)
            for dt,feedback in (grid if name=='mean' else [grid[-2]]):
                row=step(F,dt,end,feedback)
                tt=row[:,0];A=np.interp(tt,t,a);err=row[:,1]/A-1
                assert np.isfinite(row).all() and row[:,4].min()>=0
                r=[name,dt,feedback,np.sqrt(np.mean(err**2)),np.max(abs(err)),np.interp(today,tt,row[:,2]),np.interp(today,t,h),V[-1]/np.interp(today,t,h)**2,row[-1,2],np.interp(tt[-1],t,h),math.sqrt(V[-1]),row[-1,1]]
                w.writerow(r)
                print(name,np.round(r[1:],7))
                if name=='mean' and dt==grid[-1][0]:
                    for j in np.unique(np.linspace(0,len(tt)-1,501).astype(int)):
                        q.writerow([dt,feedback,*row[j],A[j],np.interp(tt[j],t,h)])
