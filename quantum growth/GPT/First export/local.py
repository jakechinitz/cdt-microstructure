from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Record root'))
"""History diagnostic. No sign appears in root preparation or in the unconditioned propagator."""
import numpy as np,csv
from scipy.fft import dst
from scipy.special import jv
from scipy.sparse import diags
from filters import evolve
def sectors(n,d,phi):
    # Diagonalise (S1 S2 - adjoint)/(2i) on each fixed-difference chain.
    # In the negative kinetic branch its sign agrees with the outward sign for a common plane wave.
    y=np.arange(len(n))-n*(n+1)//2
    signed=n-2*y
    cols=np.zeros((3,len(n)),complex)
    for v in range(-max(n),max(n)+1):
        j=np.arange(abs(v),n[-1]+1,2,dtype=int)
        idx=(j*(j+1)//2)+(j-v)//2
        phases=(-1j)**(np.arange(len(j))%4)
        z=dst(phi[idx]/phases,type=1,norm='ortho')
        code=np.sign(len(j)-1-2*np.arange(len(j)))
        for ii,s in enumerate((1,-1,0)):
            cols[ii,idx]=phases*dst(z*(code==s),type=1,norm='ortho')
    assert np.linalg.norm(cols.sum(0)-phi)<1e-10
    assert np.linalg.norm(cols[0]-cols[1].conj())<1e-10
    return cols
def prop(H,u):
    D=abs(H).sum(axis=1).A1-abs(H.diagonal())
    lo=min(H.diagonal()-D);hi=max(H.diagonal()+D)
    m=(hi+lo)*.5;s=.501*(hi-lo)
    Q=(H-diags(np.full(len(D),m)))/s
    z=np.arange(int(s+16*np.cbrt(s)+34))
    cf=2*(-1j)**(z%4)*jv(z,s);cf[0]*=.5
    a=u.T;b=Q@a;y=cf[0]*a+cf[1]*b
    for c in cf[2:]:
        a,b=b,2*(Q@b)-a;y+=c*b
    return np.exp(-1j*m)*y.T

# prop(tH) propagates for time t. First two functions reproduced from branches.py.
def measures(n,phi):
    p=abs(phi)**2
    w=p.sum(axis=1)
    return np.array([np.bincount(n,weights=x) for x in p]),w

def run(N,r,start,wr):
    H,C,n,d,u=next(evolve(N,r,start,times=(0.,.5,1.),states=True))
    x=n-(np.arange(len(n))-n*(n+1)//2)
    assert abs(2*x-n-d).min()==0 and np.all(abs(2*x-n)==d)
    mask=x>start//2
    v=sectors(n,d,u[0])
    flag=[]
    for step in range(3):
        if step:v=prop(.5*H,v)
        assert np.linalg.norm(v.sum(0)-u[step])<1e-9
        p=abs(v)**2
        a=p[:,mask].sum(1)/p.sum(1)
        flag.append(.5+.5*abs(a[0]-a[1]))
    assert abs(flag[0]-.5)<1e-10
    m=u[1]
    parts=np.array([m*mask,m*~mask])
    E0=np.vdot(m,H@m).real
    E1=np.vdot(parts.T,H@parts.T).real
    Y=abs(m)**2@(n+2)
    J0=-2*np.vdot(m,C@m).imag
    J1=-2*np.vdot(parts.T,C@parts.T).imag
    f=prop(.5*H,parts)
    assert np.linalg.norm(f.sum(0)-u[-1])<1e-9
    assert abs(np.vdot(f.T,H@f.T).real-E1)<1.e-8
    y=measures(n,f)[0].sum(0)
    a=measures(n,u[-1:])[0][0]
    V=np.arange(len(y))+2
    K=np.vdot(m,C@m).real*2
    assert abs(K+2*r*Y+E0)<1e-8
    row=[N,r,*flag,Y,E0,E1,(E1-E0)/Y,K/Y,J0/Y,J1/Y,a@V,y@V,.5*abs(a-y).sum(),y[-10:].sum()]
    print(np.round(row,7),flush=True)
    wr.writerow(row)
if __name__=='__main__':
    with open('local.csv','x',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('cap r initial half final mean_half E_before E_local local_dE_per_V all_dE_per_V J_before_per_V J_after_per_V final_mean final_local TV edge'.split())
        for N in (360,498):
            for r in (.99,.85):
                run(N,r,96,wr);f.flush()
