"""Independent checks of the four-input/six-pair rule in Space from bits, Part 23.
Discrete derivatives in coordinates with time t and spatial coordinate X=x/c, c=1/3.
"""
import numpy as np,itertools,csv
from pathlib import Path
from collections import defaultdict
here=Path(__file__).resolve().parent
s=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
d=s/np.sqrt(3)
def test():
    rng=np.random.default_rng(117)
    p=np.exp(1j*rng.uniform(-np.pi,np.pi,size=(3200,4)))
    diff=1-p
    dt=diff.mean(1);dx=diff@d/4
    wave=dt**2-(dx**2).sum(axis=1)
    pair=sum(p[:,i]*p[:,j] for i in range(4) for j in range(i))/6
    err=abs(wave-(1-.5*p.sum(1)+pair)).max()
    assert err<5e-15
    print('wave residual',err)
    # arbitrary discrete perturbations: flat-background linearized Einstein tensor
    # Rmn=(d_m a_n+d_n a_m - Box hmn - d_m d_n tr(h))/2, a_n=d^k hkn
    eta=np.diag([-1.,1,1,1])
    der=np.column_stack([dt,dx]);up=der@eta
    h=rng.normal(size=(len(dt),4,4));h=h+h.transpose(0,2,1)
    def outer(x,y):return x[:,:,None]*y[:,None,:]
    def trace(x):return np.einsum('ab,zab->z',eta,x)
    def div(x):return np.einsum('za,zab->zb',up,x)
    def ein(x):
        v=div(x)
        ric=.5*(outer(der,v)+outer(v,der)+wave[:,None,None]*x-outer(der,der)*trace(x)[:,None,None])
        return ric-.5*eta*trace(ric)[:,None,None]
    xi=rng.normal(size=(len(dt),4))
    bianchi=abs(div(ein(h))).max()
    gauge=abs(ein(outer(der,xi)+outer(xi,der))).max()
    print('Bianchi',bianchi,'gauge',gauge)
    assert max(bianchi,gauge)<5e-13
    # Q acting on a plane wave. Roots of the one-step modal recurrence.
    p=np.exp(-1j*rng.uniform(-4,4,size=(24000,3))@d.T)
    a=p.mean(1);b=sum(p[:,i]*p[:,j] for i in range(4) for j in range(i))/6
    root=np.sqrt(a*a-b);print('largest |root|',max(abs(a+root).max(),abs(a-root).max()))
    assert max(abs(a+root).max(),abs(a-root).max())<1+1e-12
def wrap(x):
    v=np.asarray(x);return tuple(v-v.min())
def shift(x,i):
    y=list(x);y[i]+=1;return wrap(y)
def source():
    # periodic train on the line (m,m,m,m). Coordinates are exponents of the four past shifts.
    def empty():return defaultdict(lambda:np.zeros((4,4)))
    zero=(0,)*4
    old=empty();W=defaultdict(lambda:np.zeros(4))
    for ii in itertools.permutations(range(4)):
        x=zero
        for i in ii:
            W[x][i]+=1/24
            x=shift(x,i)
    x=zero
    for i in range(4):
        old[x][0,0]=1
        x=shift(x,i)
    J={x:np.r_[w.sum()/4,3*w@d/4] for x,w in W.items()}
    new=empty()
    for x,u in J.items():
        for y,v in J.items():
            new[wrap(np.add(x,y))]+=np.outer(u,v)
    def check(T):
        q=defaultdict(lambda:np.zeros(4))
        for x,u in T.items():
            for j in range(4):
                v=np.r_[1,d[j]]@u/4
                q[x]+=v;q[shift(x,j)]-=v
        return max(abs(z).max() for z in q.values())
    print('steady cycling single-site T00 divergence',check(old),'symmetric stencil divergence',check(new))
    assert check(new)<1e-14 and check(old)>.1
    sums=np.zeros((4,4,4));sources=[];flux=[]
    with open(here/'room_source.csv','w',newline='') as f:
        out=csv.writer(f);out.writerow('i j k l phase rho pressure source flux_over_rho'.split())
        for x,u in sorted(new.items()):
            phase=sum(x)%4
            u*=4
            sums[phase]+=u
            rho=u[0,0];p=u[1:,1:].trace()/3
            flux.append(np.linalg.norm(u[0,1:])/rho)
            sources.append(rho-p)
            out.writerow([*x,phase,rho,p,rho-p,flux[-1]])
    assert np.allclose(sums,np.diag([1,0,0,0]))
    print('sites',len(new),'min(rho-p)',min(sources),'largest flux/density',max(flux),'divergence normalized',check(new))
    # A stationary profile convolved on the spatial sublattice of phase 0 preserves the divergence.
    # Compare every shifted profile value to exp(-|x|/ell) via the triangle inequality.
    for ell in [2,4,8,16,32]:
        limits=np.zeros((4,3))
        for x,T in new.items():
            limits[sum(x)%4]+=np.expm1(np.linalg.norm(np.array(x)@d)/ell)*np.array([
                T[0,0],np.linalg.norm(T[0,1:]),np.linalg.norm(T[1:,1:],ord=2)])
        cost=max(limits@np.array([1,2,1]))
        print('width',ell,'worst sufficient bound',cost)
    assert cost<1
if __name__=='__main__':test();source()
