"""Experimental one-winding harmonic coordinate. No input dates. Only for b1=1.
Reject the result unless all signs, including those inside simplices, pass.
"""
from catalogue import check,seed,facets,C
from edge_move import refine
import math,numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import lsqr
from scipy.interpolate import BSpline
import csv,json
def winding(K,T):
    s,d=check(K,T)
    if s!='ok':raise ValueError(s)
    E=facets(K,2);F=facets(K,3);V=sorted(set().union(*K))
    ix={e:i for i,e in enumerate(E)};w=np.array([len(E[e]) for e in E])
    a=np.array([d.get(e,0) for e in E],float)
    def incidence(rows,n):
        i,j,x=zip(*((r,k,v) for r,row in enumerate(rows) for k,v in row))
        return sp.csr_matrix((x,(i,j)),shape=(len(rows),n))
    D=incidence([[(ix[i,j],1),(ix[j,k],1),(ix[i,k],-1)] for i,j,k in F],len(E))
    vi={v:i for i,v in enumerate(V)}
    B=incidence([[(vi[i],-1),(vi[j],1)] for i,j in E],len(V))
    # H=ker(D) intersect ker(B^T W). Project sqrt(W) a onto the scaled kernel.
    W=sp.diags(np.sqrt(w));U=sp.diags(1/np.sqrt(w))
    A=sp.vstack([D@U,B.T@W],format='csr')
    b=W@a
    x=lsqr(A.T,b,atol=1e-13,btol=1e-13,iter_lim=max(1000,5*len(E)))[0]
    h=U@(b-A.T@x)
    if np.max(abs(h))<1e-8:raise ValueError('no oriented harmonic coordinate')
    h/=max(abs(h))
    if max(abs(D@h))>1e-7 or max(abs(B.T@(w*h)))>1e-7:raise ValueError('residual')
    # Lift a spanning tree. Require all fundamental periods to be integer multiples
    # of the smallest detected period. This conservatively rejects some valid cycles.
    nbr={v:[] for v in V}
    for (i,j),v in zip(E,h):nbr[i].append((j,v));nbr[j].append((i,-v))
    u={V[0]:0.};q=list(u)
    for i in q:
        for j,z in nbr[i]:
            if j not in u:u[j]=u[i]+z;q.append(j)
    period=np.abs(h-B@np.array([u[i] for i in V]));nz=period[period>1e-6]
    if not nz.size:raise ValueError('no winding')
    P=min(nz)
    if np.max(abs(period/P-np.round(period/P)))>1e-6:raise ValueError('unresolved periods')
    return {i:u[i]/P for i in V},dict(zip(E,h/P)),d

def metric_data(K,T,h):
    S=sorted(K);D=np.zeros((len(S),5,5))
    for i,j in C(range(5),2):D[:,i,j]=D[:,j,i]=[-1 if (s[i],s[j]) in T else 1 for s in S]
    G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2
    g=np.array([[h[s[0],v] for v in s[1:]] for s in S])
    norm=np.einsum('bi,bij,bj->b',g,np.linalg.inv(G),g)
    vol=np.sqrt(-np.linalg.det(G))/24
    return S,g,norm,vol

def density(times,n):
    # Uniform barycentric 4-volume pushed through a linear time coordinate.
    # The normalized cubic spline integrates exactly by two nodes per subinterval.
    t=np.sort(times);tol=1e-10
    t=np.round(t,10)
    if t[-1]-t[0]<tol:raise ValueError('flat time')
    fun=BSpline.basis_element(t,extrapolate=False)
    a=np.union1d(t,np.arange(math.ceil(t[0]*n),math.ceil(t[-1]*n))/n)
    a=a[(a>=t[0])&(a<=t[-1])]
    m=(a[1:]+a[:-1])/2;d=np.diff(a)/2
    mass=d*(fun(m-d/np.sqrt(3))+fun(m+d/np.sqrt(3)))*4/(t[-1]-t[0])
    assert abs(mass.sum()-1)<1e-7
    return np.bincount(np.floor(n*m).astype(int)%n,weights=mass,minlength=n)
def measure(K,T,bins=36):
    u,h,d=winding(K,T)
    return assess(K,T,u,h,d,bins)
def assess(K,T,u,h,d,bins=36):
    S,g,r,v=metric_data(K,T,h)
    fwd=sum(h[e]*a<=1e-10 for e,a in d.items())
    bad=r>=-1e-10
    z=dict(n4=len(K),wrong_direction=int(fwd),not_timelike=int(bad.sum()),bad_fraction=float(v[bad].sum()/v.sum()),clock_ok=bool(not bad.any() and not fwd),area_cv=None,lapse_cv=None,period_mean_lapse=None)
    if not z['clock_ok']:return z,None
    weights=np.asarray([density(u[s[0]]+np.r_[0,dx],bins) for s,dx in zip(S,g)])
    rate=np.sqrt(-r)
    area=(v*rate)@weights*bins
    lapse=(v@weights*bins)/area
    assert abs(area@lapse/bins-v.sum())<1.e-7
    z.update(area_cv=float(area.std()/area.mean()),lapse_cv=float(lapse.std()/lapse.mean()),period_mean_lapse=float(lapse.mean()))
    return z,dict(spatial_volume=area.tolist(),mean_lapse=lapse.tolist())
def series(nt,mode,steps):
    K,T=seed(nt);ab=[(5*t+i,5*((t+1)%nt)+i) for t in range(nt) for i in (0,4)]
    for j in range(steps+1):
        if j in (0,1,2,4,8,16,32):
            z,p=measure(K,T)
            yield dict(nt=nt,mode=mode,steps=j,**z),p
        if j<steps:
            i=0 if mode=='one' else j%len(ab)
            a,b=ab[i];K,T,m=refine(K,T,tuple(sorted((a,b))));ab[i]=(m,b)
if __name__=='__main__':
    with open('clock.csv','x',newline='') as out,open('profiles.jsonl','x') as pp:
        for n in (4,7):
            for mode in ['one','spread']:
                for z,p in series(n,mode,32):
                    if not out.tell():wr=csv.DictWriter(out,fieldnames=z);wr.writeheader()
                    wr.writerow(z);out.flush()
                    if p:pp.write(json.dumps(dict(**z,**p))+'\n')
                    if z['steps'] in (0,1,32):print(n,mode,z['steps'],z['wrong_direction'],z['not_timelike'],z['bad_fraction'],z['area_cv'])
