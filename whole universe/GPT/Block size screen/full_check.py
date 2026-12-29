from scan_run import *
from collections import defaultdict
from itertools import combinations
from functools import lru_cache
import math
from analyze import verify,save
@lru_cache(None)
def simplex(tags,a):
    d=np.zeros((5,5))
    for (i,j),k in zip(combinations(range(5),2),tags):d[i,j]=d[j,i]=a if k else 1
    # Euclidean embedding. Project both remaining vertices away from the triangle.
    xyz=np.vstack([np.zeros((1,4)),np.linalg.cholesky((d[0,1:,None]+d[0,None,1:]-d[1:,1:])/2)])
    out=[]
    for tri in combinations(range(5),3):
        B=xyz[list(tri[1:])]-xyz[tri[0]]
        area=math.sqrt(np.linalg.det(B@B.T)/.75)
        Y=xyz[sorted(set(range(5))-set(tri))]-xyz[tri[0]]
        Y-=Y@B.T@np.linalg.solve(B@B.T,B)
        theta=math.acos(Y[0]@Y[1]/np.linalg.norm(Y[0])/np.linalg.norm(Y[1]))
        out.append((tri,area,theta))
    return abs(np.linalg.det(xyz[1:]))*4/math.sqrt(5),out
def check(l,k,quick,sw):
    a=(.8,1.,1.2)[l];stem=name(l,k,quick);tag=f'{stem}_{sw}'
    r=verify(tag)
    q=np.loadtxt(stem+'.geom',delimiter=',')[sw//10]
    areas={};angles=defaultdict(list);z=defaultdict(float);vol=0
    for u in np.loadtxt(tag+'.txt',dtype=int).tolist():
        v,t=simplex(tuple(abs(x) for x in u[5:]),a)
        for x in u[:5]:z[x]+=v
        vol+=v
        for p,y,g in t:
            tri=tuple(sorted(u[i] for i in p))
            assert abs(areas.setdefault(tri,y)-y)<1e-10
            angles[tri].append(g)
    lam=.8+math.log(2)*(2-5*math.acos(.25)/math.pi)
    w=math.log(2)*math.fsum(areas[h]*(1-math.fsum(t)/(2*math.pi)) for h,t in angles.items())-lam*vol-.0005*(vol-512)**2
    delta=max(abs(vol-q[1]),abs(w-q[2]),abs(max(z.values())/vol-q[4]))
    assert delta<1.e-7,(delta,stem)
    return dict(**r,alpha=a,vol=vol,lnW=w,maxerror=delta)
if __name__=='__main__':
    quick=sys.argv[1]=='quick'
    out=[check(l,k,quick,sw) for k in [0,1] for l in [0,1,2] for sw in [0,300 if quick else 10000]]
    save('checked_'+sys.argv[1]+'.csv',out);print(max(r['maxerror'] for r in out))
