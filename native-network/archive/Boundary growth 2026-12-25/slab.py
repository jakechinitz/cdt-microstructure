"""Four-dimensional lateral boundary of a convex interpolation in five Euclidean coordinates."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from zones import dirs,volumes
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
import numpy as np, csv
pi=np.pi
def boundary(d):
    n=len(d)
    faces={};walls={}
    for tri in combinations(range(n),3):
        v=d[list(tri)]
        norm=np.array([(-1)**i*np.linalg.det(np.delete(v,i,axis=1)) for i in range(4)])
        norm/=np.linalg.norm(norm)
        for s in [-1,1]:
            z=sum(1<<j for j in range(n) if j not in tri and s*norm@d[j]>0)
            ids=tuple(z+sum((1<<i)*e for i,e in zip(tri,b)) for b in product((0,1),repeat=3))
            f=tuple(sorted(ids))
            faces[f]=(tri,ids,norm*s)
            for i in range(3):
                pair=tuple(j for j in tri if j!=tri[i])
                for side in range(2):
                    q=tuple(k for k in ids if ((k>>tri[i])&1)==side)
                    walls.setdefault(tuple(sorted(q)),[]).append((f,pair,q))
    assert all(len(w)==2 for w in walls.values())
    return faces,walls
@lru_cache(None)
def recipe(wedge):
    if wedge:
        x=np.array([(*a,*b) for a in product((0,1),repeat=2) for b in [(0,0),(1,0),(0,1)]])
        tests=[(-np.eye(4)[i],0) for i in range(4)]+[(np.eye(4)[i],1) for i in [0,1]]+[(np.array([0,0,1,1]),1)]
    else:
        x=np.array(list(product((0,1),repeat=4)))
        tests=[(s*np.eye(4)[i],int(s>0)) for i in range(4) for s in [-1,1]]
    sides=[np.flatnonzero(x@n==b) for n,b in tests]
    hinges=[]
    for i,j in combinations(range(len(sides)),2):
        h=np.intersect1d(sides[i],sides[j])
        if len(h)==0:continue
        assert len(h) in (3,4)
        rel=(x[h[1:]]-x[h[0]]).astype(float)
        mat=min(combinations(rel,2),key=lambda a: np.linalg.det(np.array(a)@np.array(a).T))
        hinges.append((h,i,j,np.array(mat),.5 if len(h)==3 else 1.))
    return sides,np.array([n for n,b in tests]),hinges
def make(d,tau,addition=True,reverse=False):
    new=d[-1] if addition else np.zeros(4)
    u=d[:-1] if addition else d;m=len(u)
    faces,ridges=boundary(u)
    top=boundary(d)[0] if addition else faces
    lower={tuple(2*j for j in f) for f in faces}
    upper={tuple(2*j+1 for j in f) for f in top}
    rims=Counter();areas={};angles=Counter()
    # Ambient roles of the 4 spanning vectors of each building block are columns in R^5.
    vol=0.;wvol=0.;count=0;ht=-tau if reverse else tau
    def add(ids,axes,wedge=False):
        nonlocal vol,wvol,count
        sides,normals,hinges=recipe(wedge)
        gram=axes@axes.T
        inv=np.linalg.inv(gram);det=np.linalg.det(gram)
        assert det>0
        vol+=np.sqrt(det)*(.5 if wedge else 1.)
        if wedge:wvol+=np.sqrt(det)/2;count+=1
        dots=normals@inv@normals.T
        q=np.sqrt(np.diag(dots))
        th=np.arccos(np.clip(-dots/np.outer(q,q),-1,1))
        for a in sides:
            key=tuple(sorted(ids[i] for i in a))
            rims[key]+=1
        for h,i,j,R,factor in hinges:
            key=tuple(sorted(ids[s] for s in h))
            area=factor*np.sqrt(np.linalg.det(R@gram@R.T))
            if key in areas:assert abs(areas[key]-area)<1.e-7
            else:areas[key]=area
            angles[key]+=th[i,j]
    sign={}
    for face,(tri,ids,norm) in faces.items():
        s=int(norm@new>0);sign[face]=s
        code=[a for v in ids for a in [2*v,2*(v+s*(1<<m))+1]]
        axes=np.zeros((4,5));axes[:3,:4]=u[list(tri)]
        axes[3]=np.r_[(s-.5)*new,ht]
        add(code,axes)
    for both in ridges.values():
        (f,pair,q),(other,_,_)=both
        if sign[f]==sign[other]:continue
        code=[a for v in q for a in [2*v,2*v+1,2*(v+(1<<m))+1]]
        axes=np.zeros((4,5));axes[:2,:4]=u[list(pair)]
        axes[2]=np.r_[-.5*new,ht];axes[3]=np.r_[.5*new,ht]
        add(code,axes,True)
    assert set(rims.values())=={1,2} and {f for f,c in rims.items() if c==1}==lower|upper
    assert count==len(top)-len(faces)
    sums=[0.,0.,0.]
    for h,area in areas.items():
        role={i%2 for i in h};idx=2 if len(role)>1 else next(iter(role))
        sums[idx]+=area*((2 if idx==2 else 1)*pi-angles[h])
    return np.array([len(faces),count,len(rims),len(angles),vol,wvol,*sums,sum(sums)])
if __name__=='__main__':
    with open('slabs.csv','x',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('seed m tau prisms wedges walls hinges vol4 wedge4 bottom top inside bend4 delta_straight delta_matched FR_error'.split())
        for seed in range(3):
            for m in (4,6,9,12):
                d=dirs(m+1,seed);v=volumes(d@d.T)
                a,b=v[-2:]
                for tau in (.5,1.,2.):
                    if tau==1.:
                        control=make(d[:-1],tau,False)
                        assert abs(control[-1]-4*pi*m*tau)<1e-6 and abs(control[4]-a*tau)<1e-6
                    r=make(d,tau);rev=make(d,tau,True)
                    err=max(abs(r-rev))
                    assert err<1e-7
                    straight=4*pi*(m+.5)*tau
                    matched=straight*2*r[4]/(a+b)
                    writer.writerow([seed,m,tau,*r,r[-1]-straight,r[-1]-matched,err])
                    f.flush()
                    if tau==1.:print(seed,m,np.round([a,b,*r[6:9],r[-1]-straight,r[-1]-matched],5),flush=True)
