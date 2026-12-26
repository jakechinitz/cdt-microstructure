"""Pyramid check for the simultaneous cone contribution using an independent angle formula."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from joint import wedge,rays4,dirs
from slab import boundary
from itertools import product,combinations
pi=np.pi
def solid(a,b,c):
    X=np.array([a,b,c])
    t=np.sqrt(max(0,np.linalg.det(X@X.T)))
    return 2*np.arctan2(t,1+a@b+b@c+c@a)
def unit(x):return x/np.linalg.norm(x)
def cone(D,t):
    # V2 of the cone over a zonotope, minus half the V2 of the base.
    m=len(D);V2=sum(np.sqrt(1-(a@b)**2) for a,b in combinations(D,2))
    if m==3:
        # intrinsic 4-space. Top faces and lateral triangles carry external angle / 2pi.
        basis=np.linalg.qr(D.T)[0]
        A=D@basis;dual=np.linalg.inv(A).T
        v=0.;norms={}
        for i in range(3):
            norms[i,1]=unit(np.r_[dual[i],-.5/t])
            norms[i,-1]=unit(np.r_[-dual[i],-.5/t])
            p,q=[a for j,a in enumerate(A) if i!=j]
            v+=2*np.linalg.norm(np.cross(p,q))*np.arccos(norms[i,1][-1])
        for i,j in combinations(range(3),2):
            k=3-i-j
            for s,b in product((-1,1),repeat=2):
                mid=.5*(s*A[i]+b*A[j])
                v+=.5*np.sqrt(t*t+mid@mid-(mid@A[k])**2)*np.arccos(norms[i,s]@norms[j,b])
        return v/(2*pi)-.5*V2
    facets,ridges=boundary(D)
    up=np.array([0.,0.,0.,0.,1.])
    normals={f:unit(np.r_[n,-.5*abs(D@n).sum()/t]) for f,(_,__,n) in facets.items()}
    val=0.;edges={}
    for ridge,items in ridges.items():
        (f,(i,j),q),(g,_,_)=items
        val+=np.sqrt(1-(D[i]@D[j])**2)*solid(up,normals[f],normals[g])
        for l in [i,j]:
            for z in q:
                if not ((z>>l)&1):edges.setdefault((z,l),[]).append((f,g))
    for (z,l),pairs in edges.items():
        mid=np.sum([(.5 if (z>>i)&1 else -.5)*d for i,d in enumerate(D) if i!=l],axis=0)
        area=.5*np.sqrt(t*t+mid@mid-(mid@D[l])**2)
        c=unit(sum(normals[f]+normals[g] for f,g in pairs))
        val+=area*sum(solid(c,normals[f],normals[g]) for f,g in pairs)
    return val/(4*pi)-.5*V2
if __name__=='__main__':
    rays=rays4(17,321);maxerr=0
    for k in (3,4,5,6):
        for t in (.2,.75,1.5):
            D=dirs(k,27)
            x=cone(D,t);y=wedge(D,t,rays)
            print(k,t,x,y,y-x)
            maxerr=max(maxerr,abs(y-x))
    print('max difference',maxerr)
