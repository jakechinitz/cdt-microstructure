import os,sys
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import json,numpy as np
from numba import njit
k,m,p=json.loads(Path('claude_rule_32k.json').read_text())['both|no size term']
assert p==0
@njit
def bond(a,b):
    return k*(a-b)**2/(a+b)
@njit
def delta(v,i,w):
    left=v[i-1];right=v[(i+1)%40];u=v[i]
    return bond(left,w)-bond(left,u)+bond(w,right)-bond(u,right)+m*(np.cbrt(w)-np.cbrt(u))
@njit
def fw(v):
    i=np.argmax(v);a=(v[i]+v.min())/2
    if v[i]<=a:return np.nan
    x=0.
    for d in (-1,1):
        z=0
        while v[(i+d*(z+1))%40]>=a:z+=1
        b=v[(i+d*z)%40];c=v[(i+d*(z+1))%40]
        x+=z+(b-a)/(b-c)
    return x
def full(v):
    u=np.roll(v,1)
    return k*np.sum((v-u)**2/(v+u))+m*np.cbrt(v).sum()
def validate():
    rng=np.random.default_rng(3125)
    for _ in range(1000):
        v=13+(32000-520)*rng.dirichlet(np.ones(40))
        i=int(rng.integers(40));j=(i+int(rng.integers(2,39)))%40
        d=rng.uniform(12-v[i],v[j]-12)
        b=v.copy();b[i]+=d;b[j]-=d
        assert abs(full(b)-full(v)-delta(v,i,b[i])-delta(v,j,b[j]))<1e-10
        assert abs(fw(v)-fw(np.roll(v,17)))<1e-10
@njit
def simulate(vs,steps,seed,track):
    np.random.seed(seed)
    sig=np.array([40.,150.,400.,900.])
    trails=np.empty((len(vs),500 if track else 0))
    hits=0
    for l in range(len(vs)):
        v=vs[l]
        for step in range(1,steps+1):
            i=np.random.randint(40)
            j=(i+np.random.randint(1,40))%40
            if (j-i)%40 not in (1,39):
                d=np.random.randn()*sig[np.random.randint(4)]
                a=v[i]+d;b=v[j]-d
                if a>12 and b>12 and np.log(np.random.random()) < -delta(v,i,a)-delta(v,j,b):
                    v[i]=a;v[j]=b;hits+=1
            if track and step%(steps//500)==0:
                trails[l,step//(steps//500)-1]=fw(v)
    return trails,hits
def stats(x):
    return dict(mean=x.mean(),sd=x.std(ddof=1),q=np.percentile(x,[5,50,95]).tolist())
if __name__=='__main__':
    validate()
    print('1000 local change checks passed',flush=True)
    q=(np.arange(40)-19.5)/(.55*32000**.25)
    a=np.maximum(np.cos(np.clip(q,-np.pi/2,np.pi/2)),0)**3
    starts={'flat':np.full((512,40),800.),'peaked':np.tile(30+30800*a/a.sum(),(512,1))}
    prev=0
    with open('width_stages.jsonl','x') as f:
        for end in (100000,200000,400000,800000):
            for idx,(name,vs) in enumerate(starts.items()):
                seed=820003+end+idx
                tracks,hits=simulate(vs,end-prev,seed,end==800000)
                assert np.abs(vs.sum(1)-32000).max()<1e-6 and vs.min()>12.
                widths=np.array([fw(r) for r in vs])
                row=dict(start=name,seed=seed,end=end,accept=hits/(len(vs)*(end-prev)),snap=stats(widths))
                if end==800000:row['averaged']=stats(tracks.mean(1))
                print(json.dumps(row),flush=True);print(json.dumps(row),file=f,flush=True)
                with open('surrogate_%s_%d.npz'%(name,end),'xb') as z:np.savez(z,volumes=vs,width=widths,tracks=tracks)
            prev=end
