"""Nonlinear, synchronous, two-Killing sector of the metric action.
No filtering, relaxation, artificial viscosity, reference expansion or constraint projection."""
import numpy as np
import csv, math, sys
from pathlib import Path
from time import perf_counter
here=Path(__file__).resolve().parent
def derivative(f,dx):
    # fourth-order centered stencil, periodic
    return (8*(np.roll(f,-1,axis=-1)-np.roll(f,1,axis=-1))-(np.roll(f,-2,axis=-1)-np.roll(f,2,axis=-1)))/(12*dx)
def seed(name,n,L):
    x=np.arange(n)*(2*np.pi/n)
    X=np.zeros(n);s=X.copy();P=X.copy();w=X.copy();u=X+1.;r=X.copy()
    if name=='uniform':
        u[:]=np.sqrt(L/3)
    elif name=='rate' or name=='reverse' or name=='novac':
        w=1.8*np.cos(2*x)
    elif name=='curved':
        P=.5*np.cos(3*x);r=-1.5*np.sin(3*x)
    elif name=='mixed' or name=='strong':
        P=.30*np.cos(2*x)+.12*np.cos(5*x+.4)
        r=-.60*np.sin(2*x)-.6*np.sin(5*x+.4)
        c=3.2 if name=='mixed' else 12
        w=c*P
        u=1.15-c*(P*P-(.30**2+.12**2)/2)/2
    elif name=='pulse':
        w=1.6*np.exp(50*(np.cos(x-np.pi)-1))
    elif name=='noisy':
        rng=np.random.default_rng(4319)
        for k in range(1,10):
            ph=rng.uniform(0,2*np.pi)
            P+=.22/k*np.cos(k*x+ph)
            r-=.22*np.sin(k*x+ph)
            w+=.45*np.cos(k*x+ph)
        # antiderivative of -wr. Initial series degree <=18, zero mean by phase.
        assert abs((w*r).mean())<1.e-12
        co=np.fft.rfft(-w*r);freq=np.arange(len(co))
        co[0]=0;co[1:]/=1j*freq[1:];co[19:]=0
        u=1.3+np.fft.irfft(co,n)
    else:raise ValueError(name)
    assert u.min()>0
    k=(L-u*u+w*w+r*r)/(2*u)
    if name=='reverse':k,u,w=-k,-u,-w
    return np.stack((X,s,P,k,u,w,X.copy(),r))
def rhs(y,dx,L,local=False):
    X,s,P,k,u,w,v,r=y
    theta=k+2*u
    if local:
        Du=Dw=Dv=Dr=0.
    else:Du,Dw,Dv,Dr=derivative(y[4:],dx)*np.exp(-X)
    return np.stack((k,u,w,L+2*(Dv+v*v+r*r)-theta*k,L+Dv+2*v*v-theta*u,
                     Dr+2*v*r-theta*w,Du-k*v,Dw-k*r))
def step(y,dt,dx,L,local=False):
    a=rhs(y,dx,L,local)
    b=rhs(y+dt/2*a,dx,L,local)
    c=rhs(y+dt/2*b,dx,L,local)
    d=rhs(y+dt*c,dx,L,local)
    return y+(dt/6)*(a+2*b+2*c+d)
def diagnostic(y,dx,L):
    X,s,P,k,u,w,v,r=y
    H=(k+2*u)/3
    vol=np.exp(X+2*s);wt=vol/vol.sum()
    rms=lambda f:float(np.sqrt(np.sum(f*f*wt)))
    meanH=np.dot(H,wt)
    f=rhs(y,dx,L)
    Ds,Dp,Dk,Du,Dw,Dv,Dr=derivative(y[1:],dx)*np.exp(-X)
    cy=Du+Dw+(u+w-k)*(v+r);cz=Du-Dw+(u-w-k)*(v-r)
    con=2*k*u+u*u-w*w-2*Dv-3*v*v-r*r-L
    mom=(cy+cz)/2
    C=L/3
    b,c=u+w,u-w
    # deviations of signed sectional curvatures and the two off-diagonal entries.
    terms=[f[3]+k*k-C,f[4]+f[5]+b*b-C,f[4]-f[5]+c*c-C,
           k*b-Dv-Dr-(v+r)**2-C,k*c-Dv+Dr-(v-r)**2-C,
           b*c-v*v+r*r-C]
    tidal=np.sqrt((sum(z*z for z in terms)+2*(cy*cy+cz*cz))/6)
    sigma=np.sqrt(((k-H)**2+(b-H)**2+(c-H)**2)/3)
    return dict(Hmean=meanH,Hmin=H.min(),Hmax=H.max(),Hstd=rms(H-meanH),Hmaxerr=max(abs(H-np.sqrt(C))),
                shear=rms(sigma),Rrms=rms(tidal),Rmax=tidal.max(),
                Hamiltonian=max(abs(con)),momentum=max(abs(mom)),gradient=max(abs(v-Ds).max(),abs(r-Dp).max()),
                volmean=vol.mean(),volCV=vol.std()/vol.mean(),volratio=vol.max()/vol.min(),
                Amax=np.exp(X.max()),horizonCells=1/(max(1,np.sqrt(C))*np.exp(X.max())*dx),
                maxRate=np.max(abs(y[3:6])),peakP=max(abs(P)))
def run(name,n,T,local=False,cfl=.48,snap=(),report=.125):
    L=0 if name=='novac' else 3.
    dx=2*np.pi/n
    y=seed(name,n,L)
    times=sorted(set([0.,T]+[i*report for i in range(1,int(T/report)+1)]+list(snap)))
    save={};rows=[];t=0.;steps=0
    for end in times:
        while t<end-1.e-13:
            dt=min(cfl*dx*min(1.75,np.exp(y[0].min())),.12/max(1,abs(y[3:6]).max()),end-t)
            if dt<1.e-10 or not np.isfinite(y).all():
                raise RuntimeError((name,n,t,dt))
            y=step(y,dt,dx,L,local);t+=dt;steps+=1
        if end in snap:save[end]=y.copy()
        rows.append(dict(case=name,n=n,local=int(local),t=end,steps=steps,**diagnostic(y,dx,L)))
    return rows,save
def write(path,rows):
    with open(path,'x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    dest=here/sys.argv[1]
    dest.mkdir()
    rows=[];start=perf_counter()
    for n in map(int,sys.argv[2:]):
        for name in ('uniform','rate','curved','mixed','noisy','strong','pulse','novac','reverse'):
            T=.25 if name=='reverse' else 3.
            series,saved=run(name,n,T,snap=[0.,.125,.25,T] if T<1 else [0.,.25,.5,1.,2.,3.])
            rows+=series
            if n>=1024:
                with open(dest/(name+str(n)+'.npz'),'xb') as file:np.savez(file,**{str(t):u for t,u in saved.items()})
            print(n,name,'init ΔH',round(series[0]['Hstd'],3),'last',*[f'{series[-1][k]:.5g}' for k in ('Hmaxerr','Rrms','Rmax','volCV','Hamiltonian','momentum','horizonCells')],'elapsed',round(perf_counter()-start,1),flush=True)
        for name in ('rate','pulse'):
            series,_=run(name,n,3,True)
            rows+=series
    write(dest/'history.csv',rows)
