"""Microcanonical periodic paths. All energies are postulates of this reduced model."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np
from numba import njit
from scipy.special import logsumexp
import time,sys
K=0.125
U=1.125
@njit
def action(v,F,k):
    ans=0.
    for i in range(len(v)):
        ans+=F[v[i]]+4*k*(np.sqrt(v[i])-np.sqrt(v[i-1]))**2
    return ans

@njit
def chain(v,F,k,seed,steps,burn,stride):
    np.random.seed(seed);T=len(v)
    out=np.zeros(((steps-burn)//stride,T),np.int64)
    energy=np.zeros(len(out)); d0=action(v,F,k); drift=0.
    hit=np.zeros((16,2),np.int64); change=np.zeros(T,np.int64)
    for s in range(steps):
        # Adjacent single sites, long-range pairs, contiguous block pairs.
        for rep in range(3*T):
            a=np.random.randint(T)
            j=0
            if rep>=2*T:
                # Choose dyadic scales with probability proportional to 1/b.
                while (4<<j)<=T and np.random.rand()<.55:j+=1
            b=1<<j
            if rep<T or (j>0 and np.random.rand()<.55):r=b
            else:r=np.random.randint(b,T-b+1)
            c=(a+r)%T
            left=v[a];right=v[c];total=0
            for l in range(b):
                x=v[(a+l)%T];y=v[(c+l)%T]
                left=min(x,left);right=min(y,right);total+=x+y
            # Bounds and scale depend only on invariants of this 1D line.
            lo=1-left;hi=right-1;span=hi-lo+1
            if span<2:continue
            std=.65*np.sqrt(total/(2*b)*.125/k)
            if np.random.rand()<.12:step=np.random.randint(lo,hi+1)
            else:
                step=int(np.rint(std*np.random.randn()))
                z=(step-lo)%(2*span)
                step=lo+min(z,2*span-1-z)
            if step==0:continue
            hit[j,0]+=1
            de=0.
            for l in range(b):
                change[(a+l)%T]=step;change[(c+l)%T]=-step
            for origin in (a,c):
                for l in range(b):
                    i=(origin+l)%T;old=v[i];new=old+change[i]
                    de+=F[new]-F[old]
                    delta=np.sqrt(new)-np.sqrt(old)
                    prev=(i-1)%T;succ=(i+1)%T
                    de+=4*k*((np.sqrt(new)-np.sqrt(v[prev]+change[prev]))**2-(np.sqrt(old)-np.sqrt(v[prev]))**2)
                    if change[succ]==0:
                        de+=4*k*((np.sqrt(new)-np.sqrt(v[succ]))**2-(np.sqrt(old)-np.sqrt(v[succ]))**2)
            ok=de<=0 or np.random.rand()<np.exp(-de)
            if ok:
                d0+=de;hit[j,1]+=1
            for l in range(b):
                i=(a+l)%T;h=(c+l)%T
                if ok:v[i]+=step;v[h]-=step
                change[i]=0;change[h]=0
        # Random interval reversal preserves onsite and internal kinetic terms.
        for _ in range(3):
            a=np.random.randint(T);b=np.random.randint(2,T)
            c=(a+b-1)%T;oldL=np.sqrt(v[a-1]);oldR=np.sqrt(v[(c+1)%T])
            de=8*k*(oldL-oldR)*(np.sqrt(v[a])-np.sqrt(v[c]))
            if de<=0 or np.random.rand()<np.exp(-de):
                for j in range(b//2):
                    i=(a+j)%T;h=(c-j)%T
                    v[i],v[h]=v[h],v[i]
                d0+=de
        if s>=burn and (s-burn)%stride==0:
            ix=(s-burn)//stride;out[ix]=v;energy[ix]=action(v,F,k)
            drift=max(drift,abs(d0-energy[ix]))
    return out,energy,drift,hit

def shapes():
    z=np.random.default_rng(85093).normal(0,.65,(16384,4))
    lengths=np.exp(z-z.mean(1,keepdims=True))
    return lengths.sum(1)*.5/(2*(1/lengths).sum(1))**(1/3)

def potential(mass,model='box',u=U):
    v=np.arange(mass+1,dtype=float);v[0]=1
    F=.5*np.log(v)
    if model=='free':return F
    if model=='cube':return F+u*np.cbrt(v)
    grid=np.linspace(0,np.cbrt(mass)+1,1400)
    if model=='box':
        r=shapes()
        table=np.concatenate([np.log(len(r))-logsumexp(-u*g[:,None]*r,axis=1) for g in np.array_split(grid,40)])
        return F+np.interp(np.cbrt(v),grid,table)
    if model=='zono':
        from zones import cost
        return F+cost(v,u)
    if model=='switch':return F+u*(v>1)
    raise KeyError(model)
def start(T,M,kind):
    if kind==0:x=np.ones(T)
    elif kind==1:x=np.exp(-.5*((np.arange(T)-T//2)/(.072*T))**2)
    elif kind==2:x=1+.95*np.cos(4*np.pi*np.arange(T)/T)
    else:x=np.zeros(T);x[0]=1.
    x=x/x.sum()*(M-T);v=np.floor(x).astype(int)+1
    v[np.argsort(v-1-x)[:M-v.sum()]]+=1
    assert v.sum()==M and v.min()>=1
    return v.astype(np.int64)
def run(folder,model,L,time_factor,nstep=12000,burn=6000,stride=10,starts=(0,1,2),k=K,u=U,base=42719):
    folder=Path(folder);folder.mkdir(exist_ok=True)
    T=round(L*time_factor);M=round(4*L**4/3)
    F=potential(M,model,u)
    for j in starts:
        file=folder/f'{model}_{L}_{T}_{j}.npz'
        if file.exists():continue
        seed=base+L*199+T*997+j*13;before=time.perf_counter()
        y,e,d,h=chain(start(T,M,j),F,k,seed,nstep,burn,stride)
        assert np.all(y.sum(1)==M) and y.min()>=1 and d<1e-5
        q=y-1;w=(M-T)**2/(q*q).sum(1)
        print(file,round(time.perf_counter()-before,2),'s',round(e.mean(),1),round(w.mean(),2),round(w.std(),2),int(y.max(1).mean()),'drift',d,flush=True)
        np.savez_compressed(open(file,'xb'),paths=y,energy=e,drift=d,accept=h,settings=[k,u,seed,nstep,burn,stride])
if __name__=='__main__':
    if sys.argv[1]=='pilot':
        for L in [10,20,40]:run('pilot','box',L,6,4500,2000,10)
    else:
        for L in map(int,sys.argv[4:]):run(sys.argv[1],sys.argv[2],L,float(sys.argv[3]))
