"""Local radial field equations for the Euclidean trial cap."""
from size_kernel import quotient,F
from geometry import pocket
from cap import X,center,direct
from collections import Counter,defaultdict
from itertools import combinations
from math import pi
import numpy as np
from scipy.optimize import least_squares
assert __debug__
edges=list(combinations(range(4),2))
count=np.array([30,60,40,60,60,40])
assert edges==[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
length2=np.sum((X[:,None,:]-X[None,:,:])**2,axis=2)
def data(z):
    yy=np.r_[0,z[:2]]
    h=np.exp(z[2])
    y=np.vstack((np.c_[X,np.zeros(4)],np.r_[yy,h]))
    s=np.sum((y[:4]-y[4])**2,axis=1)
    normals=np.linalg.inv(np.c_[y,np.ones(5)])[:4].T
    normals/=np.linalg.norm(normals,axis=1)[:,None]
    ang=[];der=[];ar=[]
    for i,j in edges:
        k,l=sorted(set(range(4))-{i,j})
        ang.append(np.arccos(np.clip(-normals[k]@normals[l],-1,1)))
        D=length2[i,j]
        area=np.sqrt(4*D*s[i]-(D+s[i]-s[j])**2)/4
        grad=np.zeros(4)
        grad[i]=(D-s[i]+s[j])/(16*area)
        grad[j]=(D+s[i]-s[j])/(16*area)
        der.append(grad)
        ar.append(area)
    flux=(count-240*np.array(ang)/(2*pi))@np.array(der)
    return np.array([flux[0]+flux[1],flux[2],flux[3]]),s,1-240*np.array(ang)/(2*pi*count),np.array(der),yy,h

def assemble():
    w=pocket()
    V=quotient(w)[0]
    points=sorted({V((a,x)) for a in range(10) for x in range(10)})
    assert len(points)==20
    tet=[]
    for j,(a,r,b,q,g) in enumerate(w):
        for c,f in [(a,r),(b,q)]:
            for k,u in enumerate(F[f]):
                t,m=sorted([u,F[f][k-1]])
                tet.append([points.index(V((c,t))),points.index(V((c,m))),20+j,40+c])
    tet=np.array(tet)
    assert len(set(map(frozenset,tet)))==240
    D=np.zeros((50,50))
    for i,j in edges:
        a,b=tet[:,i],tet[:,j]
        D[a,b]=D[b,a]=length2[i,j]
    assert np.allclose(D[tet[:,:,None],tet[:,None,:]],length2)
    tri=np.array([list(set(range(5))-{i,j}) for i,j in combinations(range(5),2)])
    tri.sort(axis=1)
    full=np.c_[tet,np.full(240,50)]
    labels=np.sort(full[:,tri],axis=-1).reshape(-1,3)
    f,inv=np.unique(labels,axis=0,return_inverse=True)
    assert len(f)==770 and sum(f[:,2]==50)==290
    old=[points.index(V((w[0][0],x))) for x in F[w[0][1]]]
    return tet,D,f,inv.ravel(),old

tet,D,tri,inv,old6=assemble()
def evaluate(s,report=False,boundary=D):
    # Apex as origin. Assemble all 240 independently, allowing a different
    # squared distance at each of the 50 boundary vertices.
    r=s[tet]
    gram=(r[:,:,None]+r[:,None,:]-boundary[tet[:,:,None],tet[:,None,:]])/2
    G=np.linalg.inv(gram)
    A=np.vstack([np.eye(4),-np.ones(4)])
    normal=A@G@A.T
    d=np.sqrt(np.diagonal(normal,axis1=1,axis2=2))
    a,b=np.triu_indices(5,k=1)
    theta=np.arccos(-normal[:,a,b]/(d[:,a]*d[:,b]))
    inside=tri[:,2]==50
    deficit=np.where(inside,1.,.5)-np.bincount(inv,weights=theta.ravel()/(2*pi))
    ds=np.zeros((51,51))
    ds[:50,:50]=boundary
    ds[50,:50]=ds[:50,50]=s
    i,j,k=tri.T
    p,q,f=ds[i,k],ds[j,k],ds[i,j]
    area=np.sqrt(4*p*f-(f+p-q)**2)/4
    val=deficit@area
    grad=np.zeros_like(ds)
    for a,b,g in [(i,k,f+q-p),(j,k,f+p-q),(i,j,p+q-f)]:
        np.add.at(grad,(a,b),deficit*g/(16*area))
    if report:
        print('min Gram eigenvalue',np.linalg.eigvalsh(gram).min(),'interior deficits, turns and counts',Counter(map(float,deficit[inside].round(7))))
        print('max radial gradient by type',*(abs(grad[a:b,50]).max() for a,b in [(0,20),(20,40),(40,50)]))
        # Derivative of S w.r.t. intrinsic squared boundary edge lengths.
        print('bare cap boundary momenta on original 30 edges',Counter(map(float,grad[:20,:20][np.triu(boundary[:20,:20]>0,1)].round(8))))
    return val,grad[:50,50],grad[:50,:50]

def branch(start):
    from cap import scale,face
    opt=least_squares(lambda r:data(r)[0],start,bounds=([-5,-5,-6],[5,5,3]),
                     gtol=1e-13,ftol=1e-13,xtol=1e-13,max_nfev=250)
    flux,l,_,_,p,h=data(opt.x)
    s=np.repeat(l[[0,2,3]],[20,20,10])
    assert np.linalg.norm(flux)<1e-10
    print('height, projection',h,p,'radial lengths',np.sqrt(l[[0,2,3]]))
    val,grad,mom=evaluate(s,True)
    old=direct(h,p)
    print('cap action (area times turns), old seam convention bits',val,val*scale-face)
    assert abs(val*scale-face-old[-1])<1e-9
    assert max(abs(grad))<1e-10
    H=[]
    for eps in [1.e-5,3.e-6]:
        diff=[]
        for e in np.eye(50):
            x,a,_=evaluate(s+eps*e)
            y,b,_=evaluate(s-eps*e)
            diff.append(np.r_[(x-y)/(2*eps),(a-b)/(2*eps)])
        fd=np.array(diff)
        L=fd[:,1:]
        err=max(abs(fd[:,0]-grad))
        asym=abs(L-L.T).max()
        print('finite difference step, largest derivative mismatch, Hessian asymmetry',eps,err,asym)
        assert err<1e-7 and asym<1.e-6
        H.append((L+L.T)*.5)
    eig=np.linalg.eigvalsh(H[1])
    drift=np.linalg.norm(H[1]-H[0],ord=2)
    print('Hessian negative, positive, smallest absolute, operator drift',sum(eig<0),sum(eig>0),min(abs(eig)),drift)
    assert drift<min(abs(eig))/100
    def response(u,v):
        B=D*np.exp(u[:,None]+u[None,:])
        value,leg,edge=evaluate(v,boundary=B)
        return value,leg,((edge+edge.T)*B).sum(axis=1)
    point_momentum=response(np.zeros(50),s)[2]
    print('bare log scale momentum by vertex type',*[np.round([min(v),max(v)],9) for v in np.split(point_momentum,[20,40])])
    assert abs(point_momentum.sum()-2*val)<1e-9
    # Differentiate the stationary solution. Compare the 20 point sector
    # with an enlarged sector including all auxiliary centers.
    new14=sorted(set(range(20))-set(old6))
    for eps in [1e-5,3e-6]:
        out=[]
        for e in np.eye(50):
            f,x,_=response(eps*e,s)
            g,y,_=response(-eps*e,s)
            ds=-np.linalg.solve(H[1],(x-y)/(2*eps))
            f,x,p=response(eps*e,s+eps*ds)
            g,y,q=response(-eps*e,s-eps*ds)
            assert max(abs((x-y)/(2*eps)))<2e-4
            out.append((p-q)/(2*eps))
        J=np.array(out)
        assert np.max(abs(J-J.T))<1e-4
        cross=J[np.ix_(old6,new14)]
        sing=np.linalg.svd(cross,compute_uv=False)
        print('eps, old/new mixed singular values, new rows reached, uniform seam response norm',eps,sing,
              sum(np.linalg.norm(cross,axis=0)>1.e-7),np.linalg.norm(cross.sum(axis=0)))
        assert sing[-1]>.1
        J=(J+J.T)/2
        for left,right in [(old6,new14),(old6+[20],new14),(old6+[20],new14+list(range(21,50)))]:
            B=J[np.ix_(left,right)]
            _,d,U=np.linalg.svd(B,full_matrices=True)
            rank=sum(d>1.e-6)
            P=U[rank:]
            HH=J[np.ix_(right,right)]
            c=np.c_[-P@HH,P]
            Z=np.zeros_like(HH)
            I=np.eye(len(right))
            omega=np.block([[Z,I],[-I,Z]])
            print('input-output dimensions',B.shape,'rank',rank,'last singular value',d[-1],
                  'linear post relations',len(P),'kernel error',abs(P@B.T).max(),'post bracket',abs(c@omega@c.T).max())
            assert abs(P@B.T).max()<1e-6 and abs(c@omega@c.T).max()<1e-12
        # Local projected Fourier kernel: six momenta mapped from old data
        # and eight homogeneous fluctuation constraints in the new sector.
        R=J[np.ix_(old6,new14)]
        U,d,Vh=np.linalg.svd(R,full_matrices=True)
        null=Vh[6:]
        noise=np.sin(np.arange(14)+.5)
        y=np.cos(np.arange(14)*.8)
        x=np.cos(np.arange(6)*.3)
        newmom=J[np.ix_(new14,new14)]@y+R.T@x
        rem=newmom-J[np.ix_(new14,new14)]@y
        xback=np.linalg.lstsq(R.T,rem,rcond=None)[0]
        assert max(abs(xback-x))<1.e-12 and max(abs(null@rem))<1e-12
        print('reconstruct six max error',max(abs(xback-x)),'post residual if perturbed',np.linalg.norm(null@(rem+noise)))
        if eps==3e-6:
            # Left null basis can rotate, so compare invariant projectors.
            print('eight-dimensional projector drift',np.linalg.norm(null.T@null-last,ord=2))
        last=null.T@null
    order=old6+new14
    return val,point_momentum[order],J[np.ix_(order,order)]

if __name__=='__main__':
    for p,h in [([0,0],.5),(X[2,1:],.5),([1,1],.1)]:
        branch(np.r_[p,np.log(h)])
