"""Three-band orthogonal refinement. Real space compact filters, no fitted wave.
The resolved variables are coefficients on a diamond reference. The effective
projected stencil can couple more than the four current physical neighbours."""
from front import *
from math import comb
from model import lap
@lru_cache(None)
def filters(p):
    # Squared low-pass response /3 = (1-y)^(2p) times truncated (1-y)^(-2p),
    # y=(2-z-1/z)/3. Sum over the three alias frequencies is one.
    H=np.poly(np.tile(np.roots([1,1,1]),p)).real
    for y in np.roots([comb(2*p+j-1,j) for j in range(p)][::-1]):
        z=min(np.roots([1,3*y-2,1]),key=abs)
        H=np.convolve(H,[1,-z])
    assert abs(H.imag).max()<1e-8
    H=H.real;H*=np.sqrt(3)/sum(H)
    h=H.reshape(p,3);factors=[]
    for j in range(p-1):
        v=h[-1]/np.linalg.norm(h[-1]);P=np.outer(v,v)
        factors.append(P)
        assert abs(h[0]@v)<1.e-8
        h=(h[:-1]@(np.eye(3)-P)+h[1:]@P)
    u=h[0];v=np.cross(u,[1,0,0]);v/=np.linalg.norm(v)
    b=np.array([np.stack([u,v,np.cross(u,v)],axis=1)])
    for P in reversed(factors):
        c=np.zeros((len(b)+1,3,3));c[:-1]+=(np.eye(3)-P)@b;c[1:]+=P@b;b=c
    assert abs(b[:,:,0].ravel()-H).max()<1e-8
    return b
@lru_cache(None)
def matrix(n,p):
    b=filters(p);Q=np.zeros((3*n,3*n))
    sh=int(np.round(np.sum(np.arange(p)*np.sum(b[:,:,0]**2,1))))
    for i in range(n):
        for j,C in enumerate(b):
            k=(i+j-sh)%n
            Q[3*k:3*k+3,3*i:3*i+3]+=C
    assert abs(Q.T@Q-np.eye(3*n)).max()<1.e-10
    assert abs(np.ones(3*n)@Q-np.tile([np.sqrt(3),0,0],n)).max()<1.e-10
    return Q
def transform(x,Q):
    m=len(Q)
    z=x.reshape(-1,m,m,m)
    for ax in (1,2,3):
        z=np.moveaxis(np.tensordot(Q,z,axes=(1,ax)),0,ax)
    return z.reshape(x.shape)
class Active:
    def __init__(self,n,p):
        self.Q=matrix(n,p);self.n=n;self.set(np.zeros((n,)*3,bool))
    def set(self,mask):
        self.full=mask.all()
        a=mask.repeat(3,0).repeat(3,1).repeat(3,2)
        a[::3,::3,::3]=True
        self.enabled=np.tile(a.ravel(),2)
        assert self.enabled.sum()==2*(self.n**3+26*mask.sum())
    def project(self,x):
        if self.full:return x
        return transform(transform(x,self.Q.T)*self.enabled,self.Q)
def check():
    rng=np.random.default_rng(272)
    results=[]
    for p in [3,4,6]:
        d=Active(9,p);x=rng.normal(size=2*27**3);y=d.project(x)
        d.set(rng.random((9,)*3)>.5);z=d.project(x)
        a=abs(d.project(y)-y).max()
        b=abs(d.project(z)-z).max()
        c=abs(d.project(np.ones_like(y))-1).max()
        r=abs(z@lap(z,27)-z@d.project(lap(z,27)))/abs(z@lap(z,27))
        assert max(a,b,c,r)<1e-9
        results.append(dict(order=p,old=a,idempotent=b,constant=c,quadratic=r))
    return results
def experiment(fn,p,dt=.005,kind='wave',release='local'):
    d=json.loads(fn.read_text());s=json.loads((fn.parent/'settings.json').read_text())
    n=s['n'];m=3*n;A=Active(n,p);moves=d['moves']
    a=np.interp(np.arange(round(s['duration']/dt)+1)*dt,np.arange(len(d['scales']))*s['dt'],d['scales'])
    dist=front(n);start=d['summary']['launch']
    if start is None:start=1.e6
    vol=2*m**3
    if kind=='wave':
        u=eigen(m)[0];momentum=-1j*np.sqrt(k2)*u
    else:
        # Packet deliberately includes a range of wavelengths and both sublattices.
        x=np.indices((m,)*3).reshape(3,-1).T
        r=(np.vstack([x,x+.25])/m-[.23,.58,.32]+.5)%1-.5
        u=np.exp(-np.sum(np.sin(np.pi*r)**2,axis=1)/(.16*np.pi)**2)
        u-=u.mean()
        momentum=0*u
    src=np.stack([u,momentum])
    q=A.project(src);ref=q.copy()
    initial=np.linalg.norm(src-q)/np.linalg.norm(src)
    f=np.array([1.+0j,-1j*np.sqrt(k2)])
    def rk(q,a,b,proj):
        def rhs(x,h):
            r=lap(x[0],m) if x.ndim==2 else -k2*x[0]
            if proj:r=A.project(r)
            return np.stack([x[1]/h**3,h*r])
        h=(a+b)/2
        v=rhs(q,a);w=rhs(q+v*dt/2,h);z=rhs(q+w*dt/2,h);j=rhs(q+z*dt,b)
        return q+dt/6*(v+2*w+2*z+j)
    rows=[];events=[];begin=time.perf_counter();prev=0
    for j,h in enumerate(a):
        t=j*dt
        if j:
            q=rk(q,a[j-1],h,True);ref=rk(ref,a[j-1],h,False)
            f=rk(f,a[j-1],h,False)
        count=sum(x['t']<=t+1.e-9 for x in moves)
        if release=='hold':count=0
        if count>prev:
            old=A.enabled.sum()
            mask=dist*s['delay']<=moves[count-1]['t']-start+1.e-8
            A.set(mask)
            assert A.enabled.sum()==moves[count-1]['sites']
            events.append(dict(t=t,before=old,after=A.enabled.sum(),jump=abs(A.project(q)-q).max()))
            prev=count
        if j%round(.025/dt)==0 or j==len(a)-1:
            diff=np.linalg.norm(q[0]-ref[0])/np.linalg.norm(u)
            y=dict(t=t,sites=A.enabled.sum(),difference=diff,charge=abs(q[1].mean())/np.sqrt(k2))
            if kind=='wave':
                y['field']=np.linalg.norm(q[0]-f[0]*u)/(abs(f[0])*np.linalg.norm(u))
                y['fine']=np.linalg.norm(ref[0]-f[0]*u)/(abs(f[0])*np.linalg.norm(u))
            rows.append(y)
    summary=dict(source=fn.parent.name,dt=dt,p=p,kind=kind,release=release,initial=initial,end=rows[-1],
        peak=max(y['difference'] for y in rows),peak_charge=max(y['charge'] for y in rows),
        peak_field=max(y.get('field',0) for y in rows),seconds=time.perf_counter()-begin)
    print(summary,flush=True)
    return dict(summary=summary,events=events,rows=rows)
if __name__=='__main__':
    out=output('details');save(out/'checks.json',check())
    for i,arg in enumerate(sys.argv[1:]):
        name,p,k,release=arg.split(',')
        save(out/f'case{i}.json',experiment(base/name/'results.json',int(p),kind=k,release=release))
