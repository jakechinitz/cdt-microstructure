"""Alternative conditional likelihood using full continuous transfer interval."""
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import json, numpy as np
from pathlib import Path
from numpy.polynomial.legendre import leggauss
source=Path('C:/cdt_phase_test/ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl')
W=[]
with source.open() as f:
    for l in f:
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']>180000:break
        if r['sweeps']%200==0:W.append([s['V'] for s in r['slots']])
W=np.array(W,float)
assert W.shape==(900,2,40)
def design(v,seed):
    rng=np.random.default_rng(seed)
    ok=(np.roll(v,1,1)+np.roll(v,-1,1)>400)
    pairs=[]
    for t,row in enumerate(ok):
        pts=np.where(row)[0]
        idx=rng.integers(len(pts),size=(2,24))
        i,j=pts[idx]
        good=((i-j)%40>=3)&((j-i)%40>=3)
        pairs.extend((t,a,b) for a,b in zip(i[good],j[good]))
    t,i,j=np.asarray(pairs).T
    a,b=v[t,i],v[t,j]
    assert min(a.min(),b.min())>12
    grid,wt=leggauss(64)
    u=12+(a+b-24)[:,None]*(grid+1)/2
    x=np.column_stack((a,u))
    y=(a+b)[:,None]-x
    def vel(z,k):
        l,r=v[t,k-1,None],v[t,(k+1)%40,None]
        return (z-l)**2/(z+l)+(z-r)**2/(z+r)
    F=np.stack([vel(x,i)+vel(y,j),np.cbrt(x)+np.cbrt(y),np.log(x*y)],axis=2)
    return np.ascontiguousarray(F[:,1:]-F[:,:1]),np.log(wt),t
def fit(D,cols,length):
    F,lw,t=D
    x=np.ascontiguousarray(F[:,:,:cols]);theta=np.array([1/53,.8,0.])[:cols]
    for _ in range(15):
        p=lw-np.einsum('ijk,k->ij',x,theta);p=np.exp(p-p.max(1,keepdims=True));p/=p.sum(1,keepdims=True)
        g=np.einsum('ij,ijk->ik',p,x)
        h=(x*p[:,:,None]).reshape(-1,cols).T@x.reshape(-1,cols)-g.T@g
        change=np.linalg.solve(h,g.sum(0));theta+=change
        if abs(change).max()<1.e-9:break
    assert abs(change).max()<1e-8
    B=length//150
    A=np.zeros((B,cols))
    np.add.at(A,t//150,g)
    cov=np.linalg.inv(h)@A.T@A@np.linalg.inv(h)*B/(B-1)
    e=np.sqrt(np.diag(cov))
    e[0]/=theta[0]**2;theta[0]=1/theta[0]
    print('samples',len(t),'30k blocks',B,'Gamma,mu/Gamma,optional log',theta.round(4),'SE',e.round(4),flush=True)
for web,skip in [(0,0),(1,150)]:
    v=W[skip:,web]
    D=design(v,562+web)
    print('web',web+1,flush=True)
    for k in (2,3):fit(D,k,len(v))
