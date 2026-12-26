"""One convex sweep for all incoming generators. Use Euler curvature measures V1,V2."""
import numpy as np
from four_geometry import dirs,volumes,normals,level
from numba import njit
from scipy.stats import qmc
from pathlib import Path
import sys
pi=np.pi
@njit
def sums(p,w,d,n,m,k):
    # inherited + new triples sorted by biggest index. k new generators.
    weights=np.zeros(4096);means=np.zeros_like(weights)
    for j in range(n):
        z=.0
        for h in range(m,m+k):
            b=0.
            for i in range(4):b+=p[j,i]*d[h,i]
            z+=abs(b)*.5
        s=min(int(z*8192/k),4095)
        weights[s]+=w[j];means[s]+=w[j]*z*z
    return weights,means
@njit
def mix(w,m,k):
    out=w[:(m+k)*(m+k-1)*(m+k-2)//6].copy()
    for h in range(m,m+k):
        l=h*(h-1)*(h-2)//6
        for j in range(1,h):
            for i in range(j):
                out[l]/=(2+int(i>=m)+int(j>=m))
                l+=1
    return out
def gamma_time(P,W,d,m,k,V):
    w=mix(W,m,k)
    w,b=sums(P,w,d,len(w),m,k)
    ok=w>0;q=b[ok]/w[ok];w=w[ok]
    if (w@np.sqrt(q))>=V:return -1.
    t=V/w.sum()
    for _ in range(32):
        y,r=level(w,q,0.,t)
        if abs(y-V)<1e-11*V:break
        t-=(y-V)/r
    assert t>0 and abs(y-V)<1.e-9*V
    return t
def rays3(order,seed):
    z,phi=qmc.Sobol(2,scramble=True,seed=seed).random_base2(order).T
    z=2*z-1;r=np.sqrt(1-z*z);phi*=2*pi
    return np.array([r*np.cos(phi),r*np.sin(phi),z])
def rays4(order,seed):
    x,p,q=qmc.Sobol(3,scramble=True,seed=seed+6000).random_base2(order).T
    p*=2*pi;q*=2*pi
    return np.array([np.sqrt(x)*np.sin(p),np.sqrt(x)*np.cos(p),np.sqrt(1-x)*np.sin(q),np.sqrt(1-x)*np.cos(q)])
def wedge(D,t,rays):
    if len(D)==1:return .5*t
    if len(D)==2:return np.sqrt(t*t+.25*(1-(D[0]@D[1])**2))
    # Gaussian support integral averaged over the radial chi(4) variable.
    M=D@rays;h=.5*np.abs(M).sum(0);a=.5*(D.T@np.sign(M))
    b=h/np.sqrt(h*h+t*t)
    return pi*np.mean(3.75*h*h*(b-2*b**3/3+b**5/5)-.75*(a*a).sum(0)*(b-b**3/3)+.75*t*h*(1-b*b)**2.5)
def curvature(old,D,t,q3,q4):
    if len(D)==1:return t*.5+np.sqrt(t*t+.25*(1-(old@D[0])**2)).sum()
    # Householder frame for the orthogonal complement of each old segment.
    w=old.copy();w[:,3]+=np.where(w[:,3]>=0,1.,-1.)
    w/=np.linalg.norm(w,axis=1)[:,None]
    h=np.zeros((len(old),q3.shape[1]))
    for d in D:
        a=d[:3]-2*(w@d)[:,None]*w[:,:3]
        h+=.5*np.abs(a@q3)
    x=h*h
    return np.mean((t*t+2*x)/np.sqrt(t*t+x),axis=1).sum()+wedge(D,t,q4)
def make(seed,M=155):
    path=Path(f'joint_{seed}.npz')
    if path.exists():return
    d=dirs(M,seed);V=volumes(d@d.T);P,W=normals(d)
    old=np.load(f'geom4_{seed}.npz') if Path(f'geom4_{seed}.npz').exists() else None
    G=np.full((M+1,M+1),np.inf);C=np.zeros_like(G);heights=C.copy()
    q3=rays3(12,seed);q4=rays4(15,seed)
    hi3=rays3(14,291+seed);hi4=rays4(17,737+seed)
    checks=[]
    for m in range(4,M+1):
        C[m,m]=V[m];G[m,m]=m;heights[m,m]=1.
        for k in range(1,min(M-m,8)+1):
            v=(V[m]+V[m+k])*.5
            t=gamma_time(P,W,d,m,k,v)
            if t<0:continue
            D=d[m:m+k]
            B=curvature(d[:m],D,t,q3,q4)
            if k==1 and old is not None:assert abs(old['B'][m,m+1]-B)<1.e-5
            if m in [4,9,20,40,80,130] and k>1:
                ref=curvature(d[:m],D,t,hi3,hi4)
                checks.append((m,k,t,B,ref,B-ref))
            G[m,m+k]=G[m+k,m]=B;C[m,m+k]=C[m+k,m]=v
            heights[m,m+k]=heights[m+k,m]=t
    print(seed,'angle check max',abs(np.array(checks)[:,-1]).max(),'highest n',np.diff(np.argwhere(np.isfinite(G)),axis=1).max(),'B over mean',np.round(G[50,50:56]-50-np.arange(6)/2,4),flush=True)
    np.savez(open(path,'xb'),v=V,C=C,B=G,h=heights,tests=np.array(checks))
if __name__=='__main__':
    from direct import test
    for seed in map(int,sys.argv[1:]):
        make(seed)
        for L in [40,80,20,28,56]:
            test(seed,L,'together',factor=166/(6*L*np.sqrt(9/(24*pi))) if seed==2 else 1,steps=24000,burn=10000,source='joint')
