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
def check(N,r,writer):
    H,C,n,d,u=next(evolve(N,r,96,times=(0.,.5,1.),states=True))
    v=sectors(n,d,u[0])
    split=np.array([u[1]*(n<=96),u[1]*(n>96)])
    split_final=prop(.5*H,split)
    assert np.linalg.norm(split_final.sum(0)-u[2])<1.e-9
    copied=measures(n,split_final)[0].sum(axis=0)
    orig=measures(n,u[2:])[0][0]
    change=abs(copied-orig).sum()/2
    init_w=measures(n,v)[1]
    for i,t in enumerate([0.,.5,1.]):
        if i:v=prop(.5*H,v)
        err=np.linalg.norm(v.sum(0)-u[i])
        assert err<1.e-9
        hist,w=measures(n,v)
        assert abs(w-init_w).max()<1.e-9
        p0,p1=hist[:2]/w[:2,None]
        vol=.5+.25*abs(p0-p1).sum()
        full=.5+.25*abs(abs(v[0])**2/w[0]-abs(v[1])**2/w[1]).sum()
        flag=.5+.5*abs(p0[97:].sum()-p1[97:].sum())
        assert flag<=vol+1.e-10 and vol<=full+1.e-10
        if not i:assert abs(full-.5)<1.e-10
        edge=max(p0[-10:].sum(),p1[-10:].sum())
        row=[N,r,t,w[2],flag,vol,full,edge,change,copied[-10:].sum(),err]
        writer.writerow(row)
        print(N,r,t,np.round(row[4:10],7))
with open('records.csv','x',newline='') as f:
    wr=csv.writer(f)
    wr.writerow('cap r time zero binary volume config edge change_at_1_if_copy_at_half copied_edge recerr'.split())
    for nmax in [360,498]:
        for r in [.85,.99]:
            check(nmax,r,wr);f.flush()
