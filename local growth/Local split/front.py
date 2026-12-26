from links import *
from functools import lru_cache
from model import seed,scale,clock,Control,step,eigen
from local import use,bounded
from evolve import k2,centered
@lru_cache(None)
def prolong(n,offset=0.,width=3):
    # Evaluate a trigonometric polynomial through nearby periodic samples.
    x=(np.arange(3*n)+offset)/3
    p=np.rint(x).astype(int);s=np.arange(-width,width+1)
    E=lambda v:np.exp(2j*np.pi*np.outer(v,s)/n)
    w=(E(x-p)@np.linalg.inv(E(s))).real
    T=np.zeros((3*n,n));T[np.arange(3*n)[:,None],(p[:,None]+s)%n]=w
    assert abs(T.sum(1)-1).max()<1e-8
    return T
def grow(a,n,offset=0.,width=3):
    x=a.reshape(n,n,n,-1)
    for k in range(3):
        x=np.moveaxis(np.tensordot(prolong(n,offset,width),x,axes=(1,k)),0,k)
    return x.reshape(((3*n)**3,)+a.shape[1:])
def init_wave(g):
    u=np.r_[eigen(g.n)[0],1.]
    return np.stack([u,-1j*np.sqrt(k2)*u])
def front(n):
    # Locality on old lattice. One anchor launches a complete front.
    a=np.indices((n,)*3)
    return np.minimum(a,n-a).sum(axis=0)
def packet(q,g,f):
    n=g.n;N=g.N
    a=q[:,g.anchor].T
    u=grow(a,n)
    b=grow(a,n,.25)
    # Preserve the available B residual around a parent whose old B is retiring.
    bi=(np.rint(3*f.y-.25).astype(int)%(3*n))@np.array([(3*n)**2,3*n,1])
    parent=f.parent
    fresh=f.fine&~g.mask.ravel()[parent]
    oi=g.anchor[parent]+np.where(fresh,0,f.sub)
    A=q[:,oi].copy();C=q[:,oi+N].copy()
    A[:,fresh]=u[f.ix[fresh]].T
    C[:,fresh]=b[bi[fresh]].T
    return np.column_stack([A,C,q[:,-1]])
def measure(q,g):
    n=g.n
    u=np.exp(2j*np.pi*np.r_[g.x[:,0],g.y[:,0]]/n)
    ref=q[0,-1];x=q[0,:-1]
    norm=lambda y:np.sqrt(g.vol@(abs(y)**2)/g.vol.sum())
    a=(g.vol*u.conj())@x/g.vol.sum()
    return dict(field=norm(x-ref*u)/abs(ref),mode=abs(a-ref)/abs(ref),
         scatter=norm(x-a*u)/norm(x),momentum=abs(g.vol@q[1,:-1])/g.vol.sum()/np.sqrt(k2))
def wave(q,g,a,b,dt):
    def rhs(x,s):
        return np.stack([x[1]/s**3,s*np.r_[g.lap(x[0,:-1]),-k2*x[0,-1]]])
    mid=.5*(a+b)
    r=rhs(q,a);s=rhs(q+dt/2*r,mid);t=rhs(q+dt/2*s,mid);v=rhs(q+dt*t,b)
    return q+dt/6*(r+2*s+2*t+v)
def probe(n,delay,start,dt=.005,T=1.05):
    g=Mesh(np.zeros((n,)*3,bool));q=init_wave(g);dist=front(n)
    rows=[];moves=[]
    for j in range(round(T/dt)+1):
        t=j*dt
        if j:q=wave(q,g,np.exp(t-dt),np.exp(t),dt)
        m=t+1e-10>=start+delay*dist
        if not np.array_equal(m,g.mask):
            before=measure(q,g)
            f=Mesh(m);f.check()
            q=packet(q,g,f);g=f
            moves.append(dict(t=t,sites=2*g.N,pre=before,post=measure(q,g)))
        rows.append(dict(t=t,sites=2*g.N,**measure(q,g)))
    info=dict(n=n,delay=delay,start=start,peak=max(x['field'] for x in rows),end=rows[-1],max_charge=max(x['momentum'] for x in rows))
    print(info,flush=True);return dict(summary=info,moves=moves,rows=rows)
def pilot():
    use(bounded)
    for n in [9,11,13,15]:
        s=seed(n,3,1);r=Control(L).readings(s[:2],3)
        print(n,r['energy'],r['momentum'])
        x=grow(s.transpose(1,2,3,0,4,5).reshape(n**3,-1),n)
        z=x.reshape((3*n,)*3+(3,3,3)).transpose(3,0,1,2,4,5)
        y=Control(L).readings(z[:2],3)
        print('after',y['energy'],y['momentum'])
if __name__=='__main__':
    assert list(base.glob('gates_*/ok.json'))
    out=output('probes');pilot()
    for i,(n,d,s) in enumerate([(9,.02,2),(9,0,.34),(9,.02,.34),(9,.05,.34),(13,.015,.34)]):
        save(out/f'r{i}.json',probe(n,d,s))
