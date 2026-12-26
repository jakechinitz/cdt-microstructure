"""Real lossless two-lane lattice around a reversible graph walk."""
from ramp import *
def factor(c):
    # A(z) = z^d p((z+z^-1)/2), palindrome, degree 2d.
    d=len(c)-1
    a=np.r_[c[:0:-1]/2,c[0],c[1:]/2]
    rem=-np.convolve(a,a[::-1]);rem[2*d]+=1
    # Roots at z=1 are multiple, remove known factors first.
    b=np.array([1.])
    while abs(rem.sum())<2e-9:
        rem,t=np.polydiv(rem,[1.,-2.,1.])
        b=np.convolve(b,[1.,-1.])
    roots=np.roots(rem);keep=roots[np.argsort(abs(roots))[:len(roots)//2]]
    h=np.poly(keep)
    assert np.max(abs(h.imag))<1e-6
    b=np.convolve(b,h.real)
    b*=np.sqrt((1-a@a)/(b@b))
    ab=np.stack([a,b]);vs=[]
    for j in range(2*d):
        # leading and trailing coefficients are orthogonal. Project along the
        # perpendicular to the constant coefficient for the inverse delay.
        v=np.array([-ab[1,0],ab[0,0]])
        v/=np.linalg.norm(v)
        proj=np.outer(v,v@ab)
        ab=ab[:,:-1]-proj[:,:-1]+proj[:,1:]
        vs.append(v)
    base=ab[:,0]/np.linalg.norm(ab[:,0]);vs=vs[::-1]
    # independently reconstruct both response polynomials
    h=base[:,None]
    for v in vs:
        p=np.outer(v,v@h)
        h=np.pad(h-p,((0,0),(0,1)))+np.pad(p,((0,0),(1,0)))
    return base,vs,h
def reflect(x,s):return 2*s*(s*x).sum(1)[:,None]-x
def config(g):
    a=g.w/(160*g.vol[:,None])
    p=np.column_stack([1-a.sum(1),a])
    assert np.min(p)>0
    s=np.sqrt(p);s[:,0]+=1;s/=np.linalg.norm(s,axis=1)[:,None]
    ix=np.zeros_like(g.adj)
    for j in range(4):ix[g.adj[g.adj,j]==np.arange(len(g.adj))[:,None]]=1+j
    assert ix.min()>=1
    return s,ix
def step(x,g,s,ix,sign):
    # Walk = (site reflection, swap, site reflection) times signal reflection
    if sign==1:x[:,1:]*=-1
    x=reflect(x,s)
    x[:,1:]=x[g.adj,ix]
    x=reflect(x,s)
    if sign==-1:x[:,1:]*=-1
    return x
def lattice(x,g,c,invert=False):
    base,vs,h=factor(c);s,ix=config(g)
    v=np.stack([base,[-base[1],base[0]]],axis=1)
    def rot(v,x):
        return np.einsum('ij,jkl->ikl',v,x)
    if not invert:x=rot(v,x)
    order=list(enumerate(vs))
    for j,u in (order[::-1] if invert else order):
        # every other stage implements the delay times z^-1
        if j%2:u=np.array([-u[1],u[0]])
        z=u[0]*x[0]+u[1]*x[1]
        dz=step(z.copy(),g,s,ix,(-1 if j%2 else 1)*(-1 if invert else 1))-z
        x=x+u[:,None,None]*dz[None,:,:]
    if invert:x=rot(v.T,x)
    return x
if __name__=='__main__':
    for spec in sys.argv[1:]:
        d,e,k=spec.split(',')
        c=poly(int(d),float(e),order=int(k))
        b,v,h=factor(c);a=np.r_[c[:0:-1]/2,c[0],c[1:]/2]
        print(spec,'error',np.max(abs(h[0]-a)),'DC',h.sum(1))
