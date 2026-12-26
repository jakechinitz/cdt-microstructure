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
def check(N,r,start,writer):
    H,C,n,d,u=next(evolve(N,r,start,times=(0.,1.),states=True))
    ini=sectors(n,d,u[0])
    fin=prop(H,ini)
    err=np.linalg.norm(fin.sum(0)-u[-1]);assert err<1.e-9
    w=(abs(ini)**2).sum(1)
    assert max(abs((abs(fin)**2).sum(1)-w))<1e-9
    current=-2*np.imag(np.sum(np.conj(ini)*(C@ini.T).T,axis=1))/((abs(ini)**2)@(n+2))
    for name,sel in [('smaller',n<start),('equal',n==start),('larger',n>start)]:
        b=fin[:,sel];gram=b.conj()@b.T
        interference=abs(gram[0,1])
        mass=np.linalg.norm(u[-1,sel])**2
        writer.writerow([N,r,start,name,*w,*current,*np.real(np.diag(gram)),interference,mass,mass-np.trace(gram).real,err])
        print(N,r,name,'mass',mass,'parts',np.diag(gram).real,'cross',interference,flush=True)
with open('branches.csv','x',newline='') as f:
    writer=csv.writer(f);writer.writerow('N r start final out in zero j_out j_in j_zero joint_out joint_in joint_zero cross actual net_interference err'.split())
    for N,r in [(360,.85),(498,.85),(360,.99)]:
        check(N,r,96,writer);f.flush()
