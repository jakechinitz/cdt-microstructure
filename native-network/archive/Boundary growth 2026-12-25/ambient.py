"""Independent spatial-coordinate Rayleigh quotients on swept 4D bodies."""
from cap_data import paths
from four_geometry import normals,dirs
import numpy as np
from numba import njit
from itertools import combinations
from time import perf_counter
@njit
def spatialforms(u,p,w,pairs,h):
    M=len(u)
    cen=np.zeros_like(p)
    old_limit=0
    mats=np.zeros((M+1,9,2,4,4))
    for a in range(4,M+1):
        top=min(a+8,M)
        limit=top*(top-1)*(top-2)//6
        l=0
        for i in range(top):
            for j in range(i):
                for q in range(j):
                    for r in range(a-1 if l<old_limit else 0,a):
                        if r==i or r==j or r==q:continue
                        z=p[l,0]*u[r,0]+p[l,1]*u[r,1]+p[l,2]*u[r,2]+p[l,3]*u[r,3]
                        assert abs(z)>1.e-14
                        for f in range(4):cen[l,f]+=(.5 if z>0 else -.5)*u[r,f]
                    l+=1
        old_limit=limit
        for b in range(a,top+1):
            if not pairs[a,b]:continue
            tau=h[a,b];res=mats[a,b-a]
            l=0
            delta=np.empty(4)
            for i in range(b):
                for j in range(i):
                    for q in range(j):
                        count=int(i>=a)+int(j>=a)+int(q>=a)
                        H=0.;delta[:]=0.
                        for r in range(a,b):
                            if r==i or r==j or r==q:continue
                            z=p[l,0]*u[r,0]+p[l,1]*u[r,1]+p[l,2]*u[r,2]+p[l,3]*u[r,3]
                            for f in range(4):delta[f]+=(.5 if z>0 else -.5)*u[r,f]
                            H+=.5*abs(z)
                        D=np.sqrt(tau*tau+H*H)
                        mass=w[l]*D/(1+count);p0=tau*tau/(D*D)
                        s1=(count+1)/(count+2);s2=(count+1)/(count+3)
                        for f in range(4):
                            for g in range(f+1):
                                res[0,f,g]+=mass*((1 if f==g else 0)-p0*p[l,f]*p[l,g])
                                val=cen[l,f]*cen[l,g]+s1*(cen[l,f]*delta[g]+delta[f]*cen[l,g])+s2*delta[f]*delta[g]
                                val+=(u[i,f]*u[i,g]*(s2 if i>=a else 1)+u[j,f]*u[j,g]*(s2 if j>=a else 1)+u[q,f]*u[q,g]*(s2 if q>=a else 1))/12
                                res[1,f,g]+=mass*val
                        l+=1
            for f in range(4):
                for g in range(f):res[:,g,f]=res[:,f,g]
    return mats
def make(s):
    t=perf_counter();xs=paths(s)
    n=int(max(x.max() for x in xs))
    u=dirs(n,s);p,w=normals(u)
    pairs=np.zeros((n+1,n+1),np.bool_)
    for x in xs:
        y=x[1:];b=x[:-1]
        pairs[np.minimum(y,b),np.maximum(y,b)]=True
    joint=np.load(f'joint_{s}.npz')
    h=joint['h']
    mats=spatialforms(u,p,w,pairs,h)
    assert (mats[:,:,0,0,0]>0).sum()==pairs.sum()
    np.savez_compressed(open(f'ambient_{s}.npz','xb'),m=mats)
    print(s,n,pairs.sum(),round(perf_counter()-t,2),flush=True)
if __name__=='__main__':
    for s in range(4):make(s)
