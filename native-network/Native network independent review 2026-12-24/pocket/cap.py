"""Metric counterchecks in units d=1. The cone is a trial Euclidean 4-ball only."""
from itertools import combinations
from math import sqrt, pi, acos, log
import numpy as np

X=np.array([[-.5,0,0],[.5,0,0],[0,sqrt(2/3),0],[-1/6,sqrt(2/3),sqrt(2)/3]])
center=np.linalg.solve(2*(X[1:]-X[0]),(X[1:]**2).sum(axis=1)-.25)
radius=np.linalg.norm(X[0]-center)
scale=1.0731**2/2.7657
face=sqrt(6)*scale
def cone(height,projection=center):
    # vertices 0: T, 1: M, 2: face center, 3: cage center, 4: apex
    Y=np.vstack((np.c_[X,np.zeros(4)],np.r_[projection,height]))
    normals=np.linalg.inv(np.c_[Y,np.ones(5)])[:4].T
    normals/=np.linalg.norm(normals,axis=1)[:,None]
    def area(tri):
        i,j,k=tri
        A=Y[[j,k]]-Y[i]
        return sqrt(np.linalg.det(A@A.T))/2
    def angle(tri):
        i,j=sorted(set(range(5))-set(tri))
        return acos(np.clip(-normals[i]@normals[j],-1,1))
    # Count total independent hinges first, subtract each of 240 simplex wedges.
    boundary=0.; inside=0.
    for tri in combinations(range(5),3):
        if 4 not in tri:
            boundary+=area(tri)*(120*.5-240*angle(tri)/(2*pi))
        else:
            n={(0,1):30,(0,2):60,(1,2):60,(0,3):40,(1,3):60,(2,3):40}[tri[:2]]
            # Two sides of the same radial face spoke can exchange T and M.
            assert abs(area((0,2,4))-area((1,2,4)))<1e-12
            inside+=area(tri)*(n-240*angle(tri)/(2*pi))
    volume=240*abs(np.linalg.det(Y[1:]-Y[0]))/24
    assert abs(volume-10*(8/(3*sqrt(3)))*height/4)<1e-10
    return np.array([np.linalg.norm(Y[4]-Y[0]),volume,boundary*scale,inside*scale,(inside+boundary)*scale-face])

def direct(height,projection):
    """Independently assemble all triangles. Compute angles via perpendicular projections."""
    from geometry import pocket,quotient,F
    from collections import defaultdict
    b=pocket()
    V,_,_,_=quotient(b)
    Y=np.vstack((np.c_[X,np.zeros(4)],np.r_[projection,height]))
    lengths={};hinges=defaultdict(list);tets=set(); areas={};vol=0.
    for j,(a,r,c,s,_) in enumerate(b):
        for cell,f in [(a,r),(c,s)]:
            for i,x in enumerate(F[f]):
                t,m=sorted([x,F[f][i-1]])
                names=(V((cell,t)),V((cell,m)),('face',j),('cell',cell),('apex',0))
                simplex=frozenset(names)
                assert len(simplex)==5 and simplex not in tets
                tets.add(simplex)
                D=Y[:4]-Y[4]
                vol+=sqrt(np.linalg.det(D@D.T))/24
                for p,q in combinations(range(5),2):
                    key=frozenset((names[p],names[q]))
                    length=np.linalg.norm(Y[p]-Y[q])
                    assert abs(lengths.setdefault(key,length)-length)<1e-12
                    u,v,w=[k for k in range(5) if k not in (p,q)]
                    facekey=frozenset((names[u],names[v],names[w]))
                    B=Y[[v,w]]-Y[u]
                    A=sqrt(np.linalg.det(B@B.T))/2
                    assert abs(areas.setdefault(facekey,A)-A)<1e-12
                    e,g=(Y[[p,q]]-Y[u])@(np.eye(4)-B.T@np.linalg.solve(B@B.T,B))
                    hinges[facekey].append(acos((e@g)/np.linalg.norm(e)/np.linalg.norm(g)))
    inside=outside=0.; count=0
    for key,angles in hinges.items():
        if ('apex',0) in key:
            inside+=areas[key]*(1-sum(angles)/(2*pi))
            count+=1
        else:
            assert len(angles)==2
            outside+=areas[key]*(.5-sum(angles)/(2*pi))
    assert (len(tets),count,len(hinges)-count)==(240,290,480)
    result=cone(height,projection)
    assert np.allclose(result[1:4],[vol,scale*outside,scale*inside],atol=1e-9,rtol=0)
    return result
if __name__=='__main__':
    print('area of faceted hex in channels',face)
    print('height/d, radial length/d, volume/d^4, boundary bits, interior bits, end bits after seam deduction')
    for z in [.01,.05,.1,.2,.3,.5,.75,1,1.5,2,4,10]:
        print(z,*cone(z).round(6))
    print('trial cap expression')
    for a in [90,104.478,150,180]:
        e=.9616*(9-10*a/180)
        print(a,'end',round(e,8),'two ticks',round(2*e+8*.388,8),'three ticks',round(2*e+12*.388,8))
    print('matched-volume test at height 0.2, no volume term')
    for p in [center,[0,3,.5],[0,4,.5]]:
        r=direct(.2,p)
        print('apex projection',p,'volume, boundary, inside, end',r[1:].round(8),
              'three ticks',round(float(12*1.0731/2.7657+2*r[-1]),8))
