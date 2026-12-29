"""Region product evolution. Parity transformed basis, kinetic sign positive."""
import sys,csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jv
from scipy.sparse import diags
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"Three dimensional growth"))
from seed import build
def minsum(y):
    return np.cumsum(np.cumsum(y[:,::-1],axis=1)[:,::-1],axis=1)
def evolve(K,r,z,N,rough=False,reverse=False):
    # z=1 uses a pair, z=6 the 3 equal-size spatial classes.
    d=2 if z==1 else 3
    G=(np.ones((d,d))-np.eye(d))*z/(d-1)
    h=1/(1+z/2)
    v=1.+np.arange(N+1)
    centres=K*(1+.12*rough*np.cos(2*np.pi*np.arange(d)/d))
    init=np.exp(-.25*((v-1-centres[:,None])/K**(1/3))**2)
    init=init/np.linalg.norm(init,axis=1)[:,None]
    def terms(f):
        p=abs(f)**2
        u=2*(f[:,1:].conj()*f[:,:-1]).real
        hop=h*(v[:-1]+.5*G@minsum(p[:,1:]))
        diag=np.broadcast_to(-2*r*v,p.shape).copy()
        diag[:,1:]+=.5*h*(G@minsum(u))
        return p,u,hop,diag
    def energy(f):
        p,u,hop,_=terms(f)
        return (u*hop).sum()-2*r*(p@v).sum()
    def grad(f):
        p,u,hop,diag=terms(f)
        g=diag*f
        g[:,1:]+=hop*f[:,:-1]
        g[:,:-1]+=hop*f[:,1:]
        return g
    def rhs(t,y):
        f=y.reshape(d,-1)
        g=grad(f)
        # The per-factor scalar is a removable phase.
        g-=f*((f.conj()*g).real.sum(1))[:,None]
        return -1j*g.ravel()
    rng=np.random.default_rng(112)
    a=init+1.e-2j*rng.normal(size=init.shape)
    b=rng.normal(size=init.shape)+1j*rng.normal(size=init.shape)
    eps=1e-6
    diff=abs((energy(a+eps*b)-energy(a-eps*b))/(2*eps)-2*np.vdot(b,grad(a)).real)
    assert diff<1e-6,diff
    t=np.arange(0.,1.51 if r==.85 else 2.01,.25)
    def solve(X,t):
        s=solve_ivp(rhs,(t[0],t[-1]),X.ravel().astype(complex),method='DOP853',t_eval=t,rtol=3e-10,atol=1e-12)
        assert s.success
        return s.y.T.reshape(len(t),d,-1)
    states=solve(init,t)
    err=np.linalg.norm(solve(states[-1],t[::-1])[-1]-init) if reverse else None
    if reverse:assert err<1e-6,err
    rows=[]
    for tm,f in zip(t,states):
        P=abs(f)**2
        norm=max(abs(P.sum(1)-1))
        e=abs(energy(f)-energy(init))
        assert max(e,norm)<1e-6,(e,norm)
        m=P@v
        var=P@(v*v)-m*m
        copies=1 if z==1 else 9
        rows.append([z,K,r,int(rough),N,tm,m.mean(),m.sum()*copies,np.sqrt(max(0,var.sum()*copies)),np.std(m)/m.mean(),max(P[:,-10:].sum(1)),e,norm,diff,err])
    return rows,abs(states)**2
def exact(K,r,N,snapshots=False):
    n,x,y,A=build(N)
    H=A-diags(2*r*(n+2))
    rad=A.sum(1).A1;lo=min(H.diagonal()-rad);hi=max(H.diagonal()+rad)
    m=(hi+lo)/2;s=.501*(hi-lo)
    B=(H-diags(np.full(len(n),m)))/s
    u=np.exp(-.25*((x-K)**2+(y-K)**2)/K**(2/3));u/=np.linalg.norm(u)
    t=np.arange(0.,1.51 if r==.85 else 2.01,.25)
    j=np.arange(int(t[-1]*s+18*np.cbrt(t[-1]*s)+40))
    co=2*(-1j)**(j[:,None]%4)*jv(j[:,None],s*t);co[0]*=.5
    a=u;b=B@a;V=n+2
    F=co[0,:,None]*a+co[1,:,None]*b
    for c in co[2:]:
        a,b=b,2*(B@b)-a
        for k in np.flatnonzero(abs(c)>1e-16):
            (F[k].imag if c[k].imag else F[k].real)[:]+=b*(c[k].imag or c[k].real)
    P=abs(F)**2;mu=P@V
    assert max(abs(P.sum(1)-1))<1e-8
    assert max(abs((F.conj()*(H@F.T).T).sum(1)-u@(H@u)))<1e-7
    obs=np.array([mu,np.sqrt(P@(V*V)-mu**2),P[:,n>N-10].sum(1)]).T
    if snapshots=='amplitude':return t,x,y,F,obs
    if snapshots:return t,x,y,P,obs
    return obs
if __name__=='__main__':
    with open('states.csv','x',newline='') as out,open('pair.csv','x',newline='') as pair:
        w=csv.writer(out);w.writerow('degree K r rough cap t mean_site total sd spatial_cv edge energy_err norm_err gradient_err reverse_err'.split())
        q=csv.writer(pair);q.writerow('K r N t exact sd edge mean_error sd_error'.split())
        for K,r in [(48,.85),(48,.99),(24,.85),(24,.99),(24,1.),(48,1.)]:
            if r<1 and K==48:
                rows,p=evolve(K,r,1,320,reverse=True)
                w.writerows(rows);out.flush()
                for N in [320,448]:
                    ref=exact(K,r,N)
                    for row,(m,sd,edge) in zip(rows,ref):
                        a=[K,r,N,row[5],m,sd,edge,row[7]/m-1,row[8]/sd-1]
                        q.writerow(a)
                    pair.flush();print("pair",a,flush=True)
            for rough in [False,True]:
                for N in [224,320]:
                    rows,p=evolve(K,r,6,N,rough,reverse=(K==48 and r==.85 and rough and N==224))
                    w.writerows(rows);out.flush()
                    if N==320:
                        name=f'p{K}_{int(100*r)}_{int(rough)}.npy'
                        with open(name,'xb') as a:np.save(a,p)
                        print(name,rows[-1][6:11],flush=True)
