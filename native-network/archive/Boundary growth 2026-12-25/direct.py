"""Whole sheets using computed four-dimensional curvature and actual four-volume."""
import numpy as np
from numba import njit
from pathlib import Path
import sys
@njit
def calc(x,G,C,F,M,sig):
    e=0.;v=0.
    for i,a in enumerate(x):
        b=x[i-1]
        e+=G[a,b]+F[a]
        v+=C[a,b]
    return e+.5*((v-M)/sig)**2,v
@njit
def run(x,G,C,F,M,sig,steps,burn,seed):
    np.random.seed(seed)
    T=len(x);d=len(F)
    e,v=calc(x,G,C,F,M,sig);assert np.isfinite(e)
    out=np.empty(((steps-burn)//20,T),np.int32)
    trace=np.zeros((len(out),2));drift=0.
    for it in range(steps):
        for rep in range(2*T):
            i=np.random.randint(T)
            if rep<T:
                l=1
            else:
                l=np.random.randint(1,min(T,2<<np.random.randint(1,int(np.log2(T))+1)))
            h=1 if np.random.rand()<.5 else -1
            if l==1 and np.random.rand()<.3:h*=np.random.randint(2,5)
            # symmetric interval reversal or translation
            if l>1 and np.random.rand()<.22:
                j=(i+l-1)%T
                a=x[i-1];b=x[i];c=x[j];z=x[(j+1)%T]
                de=G[a,c]+G[b,z]-G[a,b]-G[c,z]
                dv=C[a,c]+C[b,z]-C[a,b]-C[c,z]
                de+=dv*(v-M+.5*dv)/sig**2
                if de<=0 or np.random.rand()<np.exp(-de):
                    for k in range(l//2):
                        a=(i+k)%T;b=(j-k)%T
                        x[a],x[b]=x[b],x[a]
                    e+=de;v+=dv
                continue
            de=0.;dv=0.;ok=True
            for k in range(l):
                j=(i+k)%T;a=x[j];b=a+h
                if b<4 or b>=d:ok=False;break
                c=x[j-1];z=c+h if k else c
                de+=G[z,b]-G[c,a]+F[b]-F[a]
                dv+=C[z,b]-C[c,a]
            if not ok:continue
            j=(i+l)%T;a=x[j-1];c=x[j]
            de+=G[a+h,c]-G[a,c]
            dv+=C[a+h,c]-C[a,c]
            de+=dv*(v-M+.5*dv)/sig**2
            if de<=0 or np.random.rand()<np.exp(-de):
                for k in range(l):x[(i+k)%T]+=h
                e+=de;v+=dv
        if it%20==0:
            e1,v1=calc(x,G,C,F,M,sig)
            drift=max(drift,abs(e-e1),abs(v-v1));e=e1;v=v1
            if it>=burn:
                n=(it-burn)//20;out[n]=x;trace[n,0]=e;trace[n,1]=v
    return out,trace,drift
def test(seed,L,folder='direct',factor=1,sgn=1,measure=True,mul=1,steps=18000,burn=8000,source='geom4'):
    p=Path(folder);p.mkdir(exist_ok=True)
    g=np.load(f'{source}_{seed}.npz')
    C,V,G=g['C'],g['v'],g['B'].copy()
    G[np.isfinite(G)]*=sgn*mul/(2*.9975)
    F=-np.log(np.maximum(1e-9,np.gradient(np.sqrt(V)))) if measure else np.zeros(len(V))
    dt=np.sqrt(9/(24*np.pi));M=4/3*L**4*dt;T=round(6*L*dt*factor)
    for j in range(3):
        dest=p/f'd{seed}_{L}_{T}_{j}.npz'
        if dest.exists():continue
        a=np.arange(T)
        if j==0:x=np.full(T,np.searchsorted(V,M/T))
        else:
            # Lipschitz trial starts. Search only initial budget.
            dist=abs((a+T/(2*j))%(T/j)-T/(2*j))
            choices=np.maximum(4,np.arange(4,len(V))[:,None]-np.rint(1.55*dist).astype(int))
            x=choices[np.argmin(abs(V[choices].sum(1)-M))].copy()
        x=x.astype(np.int64)
        r,e,dr=run(x,G,C,F,M,.003*M,steps,burn,39341+seed*23+L*49+j)
        v=V[r]
        print(dest,'M',round(e[:,1].mean()/M,4),'peak',int(v.max(1).mean()),'E',round(e.mean(0)[0],1),'top',r.max(),flush=True)
        assert dr<.0001
        np.savez_compressed(open(dest,'xb'),paths=v-V[4]+1,volume=v,energy=e[:,0],totals=e[:,1],m=r,settings=[sgn,measure,mul,M,steps,burn,dr])
if __name__=='__main__':
    for L in (20,28,40,56,80):
        for seed in map(int,sys.argv[1:]):test(seed,L)
