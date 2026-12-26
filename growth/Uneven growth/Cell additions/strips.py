"""Insert new tetrahedral bands into a growing (initially anisotropic) history.
The marker vector is read from validated four-port graphs. Uniform transverse
translation symmetry permits one longitudinal sample per layer of the graph."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from layers import derivative,step,diagnostic,write
from angular_flow import flow,read
from wiring import insert
import numpy as np
import math
def reference(t):
    # Unit lengths at t=0. k,u,w there are 1.72,1,1.2.
    C=np.cosh(3*t);S=np.sinh(3*t);vol=C+1.24*S
    assert vol>0
    H=(S+1.24*C)/vol
    return H+.48/vol,H-.24/vol,1.2/vol
def prep(n,dx):
    y=np.zeros((8,n));y[3:6]=np.array([1.72,1,1.2])[:,None]
    # Recover an earlier growing state, then evolve the old cells forward.
    for sign in (-1.,1.):
        for _ in range(40):y=step(y,sign*.1/40,dx,3.)
        assert np.abs(y[3:6,0]-reference(-.1 if sign<0 else 0.)).max()<2.e-8
    assert abs(y[:3]).max()<1.e-8
    # Choose units at the admission surface. Homogeneous analytic data available.
    y[:3]=0;y[3:6]=np.array(reference(0))[:,None]
    return y
def add(old,mask,mode):
    assert len(old[0])==(~mask).sum()
    assert np.all(mask[-mask.sum():])
    assert abs(old[:,0]-old[:,-1]).max()<1.e-8
    assert abs(old[6:,0]).max()<1.e-8
    out=np.empty((8,len(mask)))
    out[:,~mask]=old
    out[:,mask]=old[:,0,None]
    if mode=='sharp':out[5,mask]=0.
    elif mode=='resolved':
        phase=(np.arange(mask.sum())+.5)/mask.sum()
        out[5,mask]*=1.-np.sin(np.pi*phase)**6
    else:assert mode=='inherit'
    u=out[4,mask];w=out[5,mask]
    out[3,mask]=(3-u**2+w**2)/(2*u)
    assert np.array_equal(out[:,~mask],old)
    return out
def evolve(y,t,end,dx,method,cfl):
    if method=='angles':
        X,s,P,k,u,w,_,_=y
        A=np.exp(X);B=dx*np.exp(s+P);C=dx*np.exp(s-P)
        state=np.array([A,B,C,k*A,(u+w)*B,(u-w)*C])
    while t<end-1.e-12:
        amin=state[0].min() if method=='angles' else math.exp(y[0].min())
        dt=min(end-t,cfl*dx*amin,.012)
        if method=='angles':
            a=flow(state,dx);b=flow(state+dt/2*a,dx);c=flow(state+dt/2*b,dx);d=flow(state+dt*c,dx)
            state+=dt/6*(a+2*b+2*c+d)
        else:y=step(y,dt,dx,3.)
        t+=dt
    if method=='angles':y=read(state,dx)
    return y
def one(n,mode,method='metric',double=False,cfl=.53,trace=True):
    dx=4/n
    mask=np.load(here/f'band{n}.npy')
    old=prep((~mask).sum(),dx)
    if mode in ('refine','noadd'):
        if mode=='refine':
            dx*=len(old[0])/n
            y=old[:,0:1].repeat(n,axis=1)
        else:y=old
        mask=np.zeros(len(y[0]),bool)
    else:
        y=add(old,mask,mode)
    m=mask.sum()
    times=[0,.05,.1,.2,.375,.5,.75,1.,1.5,2.,2.5,3.]
    if double:times.append(3.375)
    t=0;rows=[];shots={}
    def measure(tag=0):
        a=diagnostic(y,dx,3.)
        k,u,w=reference(t)
        H=(y[3]+2*y[4])/3
        rel=w-y[5]
        vol=np.exp(y[0]+2*y[1])
        avg=lambda v:np.mean(v) if v.size else 0.
        M=dict(n=n,case=mode,method=method,double=int(double),cfl=cfl,t=t,stage=tag,
            active=len(y[0])*96,physVolume=dx*(4/n)**2*16*vol.sum(),
            newH=avg(H[mask]),oldH=avg(H[~mask]),oldWave=max(abs(rel[~mask])),
            newVolume=avg(vol[mask]),oldVolume=avg(vol[~mask]),
            maxDeltaH=max(abs(H-(k+2*u)/3)),**a)
        rows.append(M)
        if trace and n==3584 and method=='metric' and not double and cfl==.53:
            shots[str(t)]=np.stack((mask,H,vol,rel))
    for end in times:
        y=evolve(y,t,end,dx,method,cfl);t=end
        measure()
        if double and t==.375:
            second=np.load(here/f'second{n}.npy')
            shift=-int((n-m)//2)
            y=add(np.roll(y,shift,axis=1),second,mode)
            mask=np.r_[np.roll(mask,shift),np.ones(m,bool)]
            measure(1)
    if shots:
        with (here/f'trace_{mode}.npz').open('xb') as f:np.savez(f,**shots)
    print(n,mode,method,double,cfl,'last',*[f'{rows[-1][k]:.5g}' for k in ('Hmaxerr','Rrms','Rmax','volratio','Hamiltonian','momentum','horizonCells')],flush=True)
    return rows
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        second,data=insert(n+n//8,m=n//8)
        print('second',data,flush=True)
        with (here/f'second{n}.npy').open('xb') as f: np.save(f,second)
        rows=[]
        for mode in ('resolved','sharp'):
            rows+=one(n,mode)
        rows+=one(n,'resolved',double=True)
        if n<=1792:
            rows+=one(n,'resolved','angles',cfl=.32)
            rows+=one(n,'sharp','angles',cfl=.32)
        if n in (896,3584):
            rows+=one(n,'sharp',cfl=.21)
            for mode in ('inherit','refine','noadd'):rows+=one(n,mode)
        write(here/f'bands{n}.csv',rows)
