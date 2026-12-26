from pathlib import Path
import os,sys,time,json
from functools import lru_cache
from datetime import datetime
os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.signal import resample
from scipy.fft import fftn,ifftn,fftfreq
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'Native 3D'/'Moving web'))
import testframe as old
from frame import Control,step,clock,grad,init
from metric import dot
from native import check_ports,trace,ext,sym
L=.55
# Columns are primitive translations between like sublattices, in Cartesian coordinates.
F=(np.ones((3,3))-np.eye(3))/np.sqrt(2)
G=F.T@F
def save(f,v):
    with f.open('x') as h:json.dump(v,h,indent=1,default=lambda x:x.item())
def newdir(prefix):
    out=home/datetime.now().strftime(prefix+'_%Y%m%d_%H%M%S');out.mkdir()
    print(out.name,flush=True);return out
@lru_cache(None)
def graph(n):
    assert n%2
    m=n**3
    ids=np.arange(m).reshape((n,)*3)
    P=np.empty((2*m,4),int)
    P[:m,0]=np.arange(m)+m;P[m:,0]=np.arange(m)
    for k in range(3):
        P[:m,k+1]=np.roll(ids,1,k).ravel()+m
        P[m:,k+1]=np.roll(ids,-1,k).ravel()
    check_ports(P,np.arange(2*m)//m)
    # Recover the oriented primitive cycles A -> B on port 0, B -> A on k+1.
    for k in range(3):
        assert np.array_equal(P[P[:m,0],k+1],np.roll(ids,-1,k).ravel())
    return P
def deriv(f,k,length):
    graph(len(f)) # verified two-hop cycles, stored in contiguous tensor layout
    return old.DM(f,k,length)
old.fr.D=old.metric.D=deriv
def seed(n,vac,pattern,amp=.035,anisotropy=0.):
    graph(n)
    grid=np.indices((n,)*3).transpose(1,2,3,0)*2*np.pi/n
    A=np.zeros((n,n,n,3,3))
    for k in range(3):
        q=np.eye(3)[k]
        if pattern:q=q+np.eye(3)[(k+1)%3]
        w=np.linalg.solve(F.T,q);w/=np.linalg.norm(w)
        u=np.cross(w,np.eye(3)[np.argmin(abs(w))]);u/=np.linalg.norm(u)
        v=np.cross(w,u)
        r=grid@q+.31*k
        A+=amp*((1-.2*k)*ext(np.cos(r))*(np.outer(u,u)-np.outer(v,v))+
                  (.3+.1*k)*ext(np.sin(r))*(np.outer(u,v)+np.outer(v,u)))
    A+=np.diag([anisotropy,-anisotropy,0.])
    sq=trace(A@A)
    vec=2*np.pi*fftfreq(n,L/n)
    K=np.stack(np.meshgrid(vec,vec,vec,indexing='ij'),axis=-1)@np.linalg.inv(F)
    k2=(K*K).sum(-1);k2[0,0,0]=np.inf
    psi=np.ones((n,)*3)
    for _ in range(100):
        mass=np.mean(sq*psi**-7)/np.mean(psi**5)
        nxt=1-ifftn(fftn((mass*psi**5-sq*psi**-7)/8)/k2).real
        if abs(nxt-psi).max()<2e-14:break
        psi=nxt
    else:raise ArithmeticError()
    g=ext(psi**4)*G
    v=2*(np.sqrt((vac+.5*mass)/3)*g+ext(psi**-2)*(F.T@A@F))
    return init(np.stack([g,v]))
def pitch(z):
    return L/len(z[0])*(np.sqrt(np.linalg.det(z[0])).mean()/abs(np.linalg.det(F)))**(1/3)
def scale(z):return pitch(z)*len(z[0])/L
def transfer(z,m):
    graph(m)
    for i in (1,2,3):z=resample(z,m,axis=i)
    return z
def change(z,m):
    oldn=len(z[0]);w=transfer(z,m)
    assert oldn<m
    return w,dict(before=oldn,after=m,recovery=float(abs(transfer(w,oldn)-z).max()),volume=float(abs((scale(w)/scale(z))**3-1)))
def eigen(n):
    x=np.indices((n,)*3)[0].ravel()*2*np.pi/n
    # acoustic eigenvector along one reciprocal primitive direction
    alpha=3+np.exp(-2j*np.pi/n)
    u=np.r_[np.exp(1j*x),np.exp(1j*x)*alpha.conjugate()/abs(alpha)]
    return u,(4-abs(alpha))*4*(n/L)**2
def lap(w,n):return (w[graph(n)].sum(axis=1)-4*w)*4*(n/L)**2
def qualify():
    results=[]
    dirs=(np.ones((4,3))/4-np.vstack([np.zeros(3),np.eye(3)]))@F.T
    assert np.allclose(dirs@dirs.T,np.eye(4)*.5-.125)
    c=Control(L)
    for n in (15,19):
        z=seed(n,0,1);u,k=eigen(n)
        assert np.max(abs(lap(u,n)+k*u))<1e-8
        w,a=change(z,n+4)
        assert a['volume']<1e-10 and a['recovery']<1e-10
        homog=seed(n,3,1,0.);nxt=step(homog,c,3,.005)
        analytic=abs(nxt[0]-np.exp(.01)*G).max()
        assert analytic<1e-10
        before=c.readings(z[:2],0)
        # Short independent propagation through a forced refinement on this skew lattice
        dt=.005
        for k in range(20):
            if k==10:z=change(z,n+4)[0]
            z=step(z,c,0,dt)
        after=c.readings(z[:2],0)
        err=max(q[k] for q in [before,after] for k in ('energy','momentum'))
        print(n,err,a,analytic,flush=True)
        results.append(dict(n=n,initial=before,final=after,error=err,transfer=a,analytic=analytic))
    out=newdir('gate');save(out/'tests.json',results)
    assert max(r['error'] for r in results)<.001
    save(out/'pass.json',dict(ok=True))
if __name__=='__main__':qualify()
