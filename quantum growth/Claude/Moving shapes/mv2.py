from mv import build,top,eigsh
import numpy as np,scipy.sparse as sp,time
from scipy.optimize import minimize_scalar
from mv import j0
t0=time.time();S=[6,7,8,9,10,11,12,13];BIG=[15,17]
def lin(Ns,th,c):  # theta = e - k j^2/(N+c)^2 , linear fit
    X=np.c_[np.ones(len(Ns)),-(j0/(np.array(Ns)+c))**2];s,_,_,_=np.linalg.lstsq(X,th,rcond=None);return s,np.sqrt(np.mean((X@s-th)**2))
def study(nm,theta,sc=None,lev=None,q=False):
    # wall just beyond N: c = 1 + v (even web: 3/2)
    f=lambda v:lin(S,np.array([theta(N,v) for N in S]),1+v)[1]
    vs=np.linspace(.1,3.1,31) if nm!='x' else 0;b=vs[np.argmin([f(v) for v in vs])];r=minimize_scalar(f,bounds=(max(b-.12,.05),b+.12),method='bounded',options=dict(xatol=2e-3));v=r.x
    (e,k),rs=lin(S,np.array([theta(N,v) for N in S]),1+v);t17=theta(17,v);pr=e-k*(j0/(18+v))**2;err=100*abs(t17-pr)/abs(e-t17)
    out='%-13s v %.2f edge %.4f kappa/(edge/2) %.3f | N=17: %.5f predicted %.5f, miss %.1f%% of distance'%(nm,v,e,k/(e/2),t17,pr,err)
    if sc is not None: out+=' | scatter %.2f'%sc
    if lev: l=lev(v);out+=' | levels (even wave: 2.40 5.52) %s'%np.round(np.sqrt(np.maximum(e-l,0)/k)*(16+v),2).tolist()
    if not q: print(out,' %.0fs'%(time.time()-t0),flush=True)
    return e,k/(e/2),err,v
def web(nm,F,**kw):
    A,_=build(F,17);n0=np.concatenate([np.full(2**n,float(n)) for n in range(18)]);mem={}
    # shift-invert not needed; warm use of cached values by v
    def theta(N,v,k=1):
        key=(N,round(v,5),k)
        if key not in mem: mem[key]=top(A,n0+v,2**(N+1)-1,k)
        return mem[key] if k>1 else mem[key][0]
    s=np.asarray(A[2**12-1:2**13-1].sum(1)).ravel();u=1/np.sqrt(1.);return study(nm,theta,s.std()/s.mean(),lambda v:theta(15,v,6),**kw)
def line(nm,J,**kw):
    def theta(N,v): k=np.arange(N+1);s=1/np.sqrt(k+v);b=J[:N]*s[:-1]*s[1:];return np.linalg.eigvalsh(np.diag(b,1)+np.diag(b,-1))[-1]
    return study(nm,theta,**kw)
if __name__=='__main__':
    k=np.arange(17)+1.;line('even line',k);web('even web',np.ones((3,2,3)))
    m=np.array([1.,3.,1.]);R=.9906;F=np.zeros((3,2,3))
    for l in range(3):
        for x in range(2):
            for r in range(3): F[l,x,r]=m[l]*(R if x else 1)
    web('places 1/3',F);rng=np.random.default_rng(5)
    for d in (.3,.6):
        for s in range(3): web('loc d%.1f #%d'%(d,s),1+d*rng.uniform(-1,1,(3,2,3)))
    for b in (0,.5):
        o=[line('x',k*(1+.3*rng.uniform(-1,1,17)/k**b),q=True) if 0 else line('frozen',k*(1+.3*rng.uniform(-1,1,17)/k**b),q=True) for _ in range(12)];o=np.array(o)
        print('frozen bumps ~ size^-%.1f, 12 draws: miss %% %s | kappa ratio %s'%(b,np.round(o[:,2]).astype(int).tolist(),np.round(o[:,1],2).tolist()),flush=True)
