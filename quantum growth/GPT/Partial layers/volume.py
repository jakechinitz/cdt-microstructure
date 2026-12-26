"""Coarea volumes on the actual clock cuts. All orientations from the Delaunay embedding."""
import numpy as np,itertools,csv,sys,time
from scipy.interpolate import BSpline
from concurrent.futures import ProcessPoolExecutor
from endb import E,n3,Web
from cuts import sites
from functools import lru_cache
T=np.arange(-5,10)+.5
unit=3*abs(np.linalg.det(E))
@lru_cache(None)
def density(knots):
    assert knots[-1]>knots[0]
    return np.nan_to_num(BSpline.basis_element(knots,extrapolate=False)(T))*4/(knots[-1]-knots[0])
def key(m):
    a=np.array([p for i,p in enumerate(sites) if m>>i&1])
    a-=a.min(0)
    return min(tuple(sorted(map(tuple,a[:,p]))) for p in itertools.permutations(range(3)))
def vol(arg):
    m,R=arg
    C=[p for i,p in enumerate(sites) if m>>i&1]
    w=Web('plain','mirror',1,cells=C,R=R)
    P=np.array(w.pieces())
    t=w.tick[P]
    D=np.zeros((len(P),5,5))
    for k,p in enumerate(P.tolist()):
        for i,j in itertools.combinations(range(5),2):
            D[k,i,j]=D[k,j,i]=w.sp(p[i],p[j])
    D+=(t[:,:,None]-t[:,None,:])**2/9
    G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2
    dt=t[:,1:]-t[:,:1]
    q=np.einsum('bi,bij,bj->b',dt,np.linalg.inv(G),dt)
    # Compare the constant-t section against its signed image in background space.
    coord=np.array([v if v[0]!='y' else (.5,)+v[2:] for v in w.id])
    X=np.c_[coord@n3,w.tick]
    def det(A):return np.linalg.det(A[P[:,1:]]-A[P[:,:1]])
    ori=np.sign(det(w.X))
    assert np.all(ori!=0)
    baseline=ori*det(X)
    r=np.sqrt(np.linalg.det(G)*q)
    # Lorentzian metric differs by a dt^2 term. Its coarea must agree.
    L=G-2/9*dt[:,:,None]*dt[:,None,:]
    q2=np.einsum('bi,bij,bj->b',dt,np.linalg.inv(L),dt)
    assert np.all(q2<0) and np.all(np.linalg.det(L)<0)
    err=np.max(abs(r-np.sqrt(np.linalg.det(L)*q2)))
    assert err<1e-8
    d=(r-baseline)/(24*unit)
    I=np.flatnonzero(abs(d)>1.e-10)
    V=np.zeros(len(T))
    for i in I:V+=d[i]*density(tuple(sorted(t[i])))
    walls={}
    for p in P.tolist():
        for u in itertools.combinations(p,4):walls[u]=walls.get(u,0)+1
    outer=sum(any(walls[u]==1 for u in itertools.combinations(p,4)) for p in P[I].tolist())
    return [m,R,len(I),outer,err,d.sum(),*V]
if __name__=='__main__':
    mode=sys.argv[1]
    ids={}
    for m in range(1,256):ids.setdefault(key(m),m)
    jobs=[(m,3.3) for m in ids.values()] if mode=='regular' else [(m,4.) for m in [1,3,6,7,15,22,23,24,60,90,105,126,129,150,165,195,231,254,255]]
    print(len(jobs),unit,flush=True)
    with open('volume_'+mode+'.csv','x',newline='') as f,ProcessPoolExecutor(max_workers=2) as pool:
        w=csv.writer(f)
        w.writerow(['mask','R','changed','outer','signature_error','integral']+[str(t) for t in T])
        for row in pool.map(vol,jobs):
            w.writerow(row)
            f.flush()
            if row[0] in [1,3,6,105,255]:print(np.round(row,5),flush=True)
