"""Convex 4D Minkowski sums. Integrate finite prior of nested additions at each volume."""
import numpy as np
from numba import njit
from scipy.special import logsumexp
from pathlib import Path
def dirs(m,seed):
    a=np.random.default_rng(seed+615901).normal(size=(m,4))
    return a/np.linalg.norm(a,axis=1)[:,None]
@njit
def volumes(g):
    m=len(g);v=np.zeros(m+1)
    for k in range(2,m):
        v[k+1]=v[k]
        for j in range(1,k):
            for i in range(j):
                a=g[i,j];b=g[i,k];c=g[j,k]
                v[k+1]+=2*np.sqrt(max(0.,1-a*a-b*b-c*c+2*a*b*c))
    return v
def database():
    f=Path('directions.npy')
    if not f.exists():
        V=[]
        for i in range(512):
            d=dirs(102,i)
            V.append(volumes(d@d.T))
        np.save(open(f,'xb'),np.array(V))
    return np.load(f)
def sizes(N):
    m=N.mean(0)
    return np.sqrt(m[4:-1]*m[5:])
def select(V,N):return np.searchsorted(sizes(N),V)+4
def ratio(N,m):return .5*m/np.cbrt(N[:,m])
def weights(V,u,N):
    m=select(V,N);a=-u*np.cbrt(V)*ratio(N,m)
    return m,np.exp(a-logsumexp(a))
def cost(v,u):
    N=database();cuts=sizes(N);out=np.empty_like(v)
    for m in range(4,N.shape[1]):
        lo=0 if m==4 else int(cuts[m-5])+1
        hi=len(v) if m==N.shape[1]-1 else min(len(v),int(cuts[m-4])+1)
        if lo>=hi:break
        r=ratio(N,m)
        x=np.cbrt(v[lo:hi])
        grid=np.linspace(x[0],x[-1],40)
        E=np.log(len(r))-logsumexp(-u*grid[:,None]*r,axis=1)
        out[lo:hi]=np.interp(x,grid,E)
    assert np.all(out>0)
    return out
if __name__=='__main__':
    n=database()
    print(n.shape,n.mean(0)[[4,8,16,32,64,100]])
    for m in [4,8,16,32,64,100]:
        print(m,ratio(n,m).mean(),ratio(n,m).std())
