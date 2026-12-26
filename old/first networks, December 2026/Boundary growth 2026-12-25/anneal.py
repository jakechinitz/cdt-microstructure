"""Tight-window runs with hot equilibration. All production sweeps have the original temperature."""
from direct import run
import numpy as np
from pathlib import Path
def retry(L):
    g=np.load('joint_3.npz')
    C,V,G=g['C'],g['v'],g['B'].copy()
    G[np.isfinite(G)]/=2*.9975
    F=-np.log(np.maximum(1e-9,np.gradient(np.sqrt(V))))
    M=4/3*L**4*np.sqrt(9/(24*np.pi));T=round(6*L*np.sqrt(9/(24*np.pi)))
    p=Path('recheck');p.mkdir(exist_ok=True)
    for j in range(3):
        dest=p/f'd3_{L}_{T}_{j}.npz'
        if dest.exists():continue
        a=np.arange(T)
        if j==0:x=np.full(T,np.searchsorted(V,M/T))
        else:
            dist=abs((a+T/(2*j))%(T/j)-T/(2*j))
            choices=np.maximum(4,np.arange(4,len(V))[:,None]-np.rint(1.55*dist).astype(int))
            x=choices[np.argmin(abs(V[choices].sum(1)-M))].copy()
        x=x.astype(np.int64)
        for i,temp in enumerate([6,4,3,2,1.5]):
            run(x,G/temp,C,F/temp,M,.00075*M,3500,3480,366037+L*49+j*10+i)
        print('post warmup',j,x.min(),x.max(),flush=True)
        r,e,dr=run(x,G,C,F,M,.00075*M,38000,14000,12441+L*49+j)
        v=V[r]
        print(dest,e[:,1].mean()/M,v.max(1).mean(),r.max(),flush=True)
        assert dr<.0001
        np.savez_compressed(open(dest,'xb'),volume=v,energy=e[:,0],totals=e[:,1],m=r,settings=[1,1,1,M,38000,14000,dr,.00075])
if __name__=='__main__':
    for L in [128,96,64]:retry(L)
