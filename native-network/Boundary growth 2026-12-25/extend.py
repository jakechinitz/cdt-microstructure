"""Longer three chains each. Start from the final saved warm path for each run."""
from direct import run
from pathlib import Path
import numpy as np
from concurrent.futures import ProcessPoolExecutor
def extend(L):
    g=np.load('joint_3.npz')
    C,V,G=g['C'],g['v'],g['B'].copy()
    G[np.isfinite(G)]/=2*.9975
    F=-np.log(np.maximum(1e-9,np.gradient(np.sqrt(V))))
    M=4/3*L**4*np.sqrt(9/(24*np.pi));T=round(6*L*np.sqrt(9/(24*np.pi)))
    p=Path('extended');p.mkdir(exist_ok=True)
    for j in range(3):
        dest=p/f'd3_{L}_{T}_{j}.npz'
        if dest.exists():continue
        x=np.load(Path('recheck')/dest.name)['m'][-1].astype(np.int64)
        r,e,dr=run(x,G,C,F,M,.00075*M,112000,12000,43271+L*49+j)
        v=V[r]
        print(dest,e[:,1].mean()/M,v.max(1).mean(),r.max(),flush=True)
        assert dr<.0001
        np.savez_compressed(open(dest,'xb'),volume=v,energy=e[:,0],totals=e[:,1],m=r,settings=[1,1,1,M,112000,12000,dr,.00075])
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:list(pool.map(extend,[128,96,64]))
