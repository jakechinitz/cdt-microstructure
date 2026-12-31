"""Tensor observability on spherical tetrahedral slices. No sampler import."""
import os,sys,math,json,time,itertools,hashlib
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[k]='1'
import psutil
me=psutil.Process();me.nice(psutil.IDLE_PRIORITY_CLASS)
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'H spectral dimension'))
import measure as guard
if __name__=='__main__':job=guard.limit()
import numpy as np
import scipy.linalg as la
from scipy.spatial import ConvexHull
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert __debug__ and sha(here/'PLAN.md')=='99c5dd3b7aae69e16bf74a71e54fd6725ad884d5dcc10d1c04a946f04cfb5490'
def put(p,obj):
    b=(json.dumps(obj,indent=1,allow_nan=False,default=lambda a:a.tolist())+'\n').encode()
    if p.exists():assert p.read_bytes()==b
    else:
        with p.open('xb') as f:f.write(b)
def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)
def dot(x,y):
    return np.einsum('...i,...i->...',x,y)
def unit600():
    V=[x for x in np.eye(4)]+[x for x in -np.eye(4)]
    V+=list(itertools.product([-.5,.5],repeat=4))
    phi=(1+5**.5)/2
    for perm in itertools.permutations(range(4)):
        if np.linalg.det(np.eye(4)[list(perm)])<0:continue
        for a,b,c in itertools.product([-1,1],repeat=3):
            V.append((np.array([0.,a,b*phi,c/phi])/2)[list(perm)])
    X=np.array(V)
    T=np.sort(ConvexHull(X).simplices,1)
    assert len(T)==600 and np.allclose(dot(X,X),1)
    return X,T
def operators():
    J=np.zeros((2,3,4,4))
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        J[:,i-1,i,0]=1;J[:,i-1,0,i]=-1
        J[:,i-1,k,j]=[1,-1];J[:,i-1,j,k]=[-1,1]
    Q=[np.diag([1,-1,0])/np.sqrt(2),np.diag([1,1,-2])/np.sqrt(6)]
    for i,j in itertools.combinations(range(3),2):
        s=np.zeros((3,3));s[i,j]=s[j,i]=1/np.sqrt(2);Q.append(s)
    Q=np.array(Q)
    assert np.allclose(np.einsum('aij,bij->ab',Q,Q),np.eye(5))
    return J,Q
J,Q=operators()
def edges(T):
    e=np.vstack([T[:,[i,j]] for i,j in itertools.combinations(range(4),2)])
    return np.unique(np.sort(e,1),axis=0,return_counts=True)
def orientation(T):
    todo={};links=[[] for x in T]
    for i,row in enumerate(T.tolist()):
        for k in range(4):
            key=tuple(row[:k]+row[k+1:])
            if key in todo:
                j,l=todo.pop(key);sg=1 if (k+l)%2 else -1
                links[i].append((j,sg));links[j].append((i,sg))
            else:todo[key]=(i,k)
    assert not todo and all(len(x)==4 for x in links)
    orient=np.zeros(len(T),int);orient[0]=1;path=[0]
    for i in path:
        for j,s in links[i]:
            if not orient[j]:orient[j]=orient[i]*s;path.append(j)
            assert orient[j]==orient[i]*s
    assert len(path)==len(T)
    return orient
def chart(T):
    assert (np.diff(T,axis=1)>0).all()
    E,w=edges(T)
    d=np.bincount(T.ravel());n=len(d)
    assert (d>0).all() and len(E)==n+len(T)
    B=np.zeros((n,n));i,j=E.T
    B[i,j]=B[j,i]=w/(3*np.sqrt(d[i]*d[j]))
    lam,Y=la.eigh(np.eye(n)-B,subset_by_index=(0,min(n-1,5)))
    assert abs(lam[0])<1e-10 and lam[1]>0
    u=Y[:,1:5]*np.sqrt(d.sum()/d[:,None])
    r=np.linalg.norm(u,axis=1)
    assert r.min()>1e-14
    X=unit(u)
    return X,E,dict(n=n,t=len(T),edges=len(E),g2=len(E)-4*n+10,lam=lam[1:],min_radius=r.min()/2,
        gap=lam[5]/lam[4] if n>5 else None,split=lam[4]/lam[1],degree4=int((d==4).sum()))
def topology(X,T,E):
    M=X[T];D=np.linalg.det(M)
    bad=abs(D)<=1e-12
    signs=np.sign(D)*orientation(T)
    q=unit(np.random.default_rng(151834).normal(size=(8,4)))
    coeff=q@np.linalg.inv(M[~bad])
    hits=np.all(coeff>0,axis=-1)
    deg=signs[~bad]@hits
    fold=float(min((signs[~bad]<0).sum(),(signs[~bad]>0).sum())/len(T))
    theta=np.arccos(dot(X[E[:,0]],X[E[:,1]]).clip(-1,1))
    p99=float(np.quantile(theta,.99))
    ok=not bad.any() and np.all(deg==deg[0]) and abs(deg[0])==1 and fold<.05 and p99<np.pi/2
    return dict(degree=deg,preimages=hits.sum(0),singular=int(bad.sum()),inverted=fold,arc99=p99,arcmax=theta.max(),chart_ok=bool(ok))
def templates(X,E):
    # u is tangent at x along the shorter great circle to y.
    i,j=E.T;x=X[i];y=X[j]
    c=dot(x,y).clip(-1,1)
    s=np.linalg.norm(y-c[:,None]*x,axis=1)
    assert np.min(s)>1e-12,(s.min(),s.max())
    angle=np.arctan2(s,c)
    basis=np.einsum('paij,ej->peai',J,x)
    a=np.einsum('peai,ei->pea',basis,y)/s[None,:,None]
    assert np.max(abs(dot(a,a)-1))<1e-7
    h=np.einsum('pea,mab,peb->epm',a,Q,a).reshape(-1,10)
    z=angle/(2*np.tan(angle/2))
    H=h*z[:,None]
    # tangent rotations + scalar at every vertex, log chord observations
    A=np.zeros((len(E),len(X)*4),order='F')
    ix=np.arange(len(E))
    w=a[0]*(-.5/np.tan(angle/2))[:,None]
    for k in range(3):
        A[ix,4*i+k]=w[:,k];A[ix,4*j+k]=-w[:,k]
    A[ix,4*i+3]=.5;A[ix,4*j+3]=.5
    return H,A
def response(X,E,debug=False):
    H,A=templates(X,E)
    raw=la.svdvals(H)/np.sqrt(len(E))
    # Project using rank-revealing QR. Hold input arrays for direct residual checks.
    u,_,rank,_=la.lstsq(A,H,cond=1e-10,lapack_driver='gelsy')
    residual=H-A@u
    s=la.svdvals(residual)/np.sqrt(len(E))
    nr=la.norm(residual)/la.norm(H)
    leak=la.norm(A.T@residual)/(la.norm(A)*la.norm(H))
    result=dict(nuisance=rank,left=len(E)-rank,raw=raw,response=s,
       gain_rms=nr,projection_error=leak,condition=float(s[0]/s[-1]) if s[-1]>1e-11 else None)
    if debug:return result,H,A,residual
    return result
def transport(X,Y,links,seed):
    r=np.random.default_rng(seed)
    a,b=links[r.permutation(len(links))].T
    x=X[a];y=Y[b];k=len(x)//2
    def fit(x,y):
        u,s,vh=np.linalg.svd(x.T@y);return u@vh
    R=fit(x[:k],y[:k]);S=fit(x[k:],y[k:])
    expected=x[k:]@R
    score=dot(expected,y[k:]).mean()
    null=np.array([dot(expected,r.permutation(y[k:])).mean() for _ in range(99)])
    agree=float(np.sum(R*S)/4)
    return dict(count=len(links),dot=score,nullmax=null.max(),nullmean=null.mean(),stability=agree,
        transport_ok=bool(score>=.5 and score>null.max() and agree>=.9))
