"""Direct sparse stepping on released coefficients. No inactive amplitudes.
Only the diagnostics and test inputs are specified in the fine chart."""
from details import *
from scipy.sparse import coo_matrix
class Links:
    def __init__(self,n,p,mask):
        m=3*n
        self.n=n
        self.Q=matrix(n,p)
        # One constant component per sublattice per old block, then 26 more when allowed.
        low=3*np.indices((n,)*3).reshape(3,-1).T
        rest=np.array(np.unravel_index(np.arange(1,27),(3,)*3)).T
        cells=(low[mask.ravel(),None,:]+rest[None,:,:]).reshape(-1,3)
        xyz=np.vstack([low,cells]);self.xyz=xyz
        self.N=count=len(xyz)
        strides=np.array([m*m,m,1])
        self.ids=xyz@strides
        self.index=np.r_[self.ids,self.ids+m**3]
        order=self.ids.argsort();sorted_ids=self.ids[order]
        # P A <- B is I plus three negative coordinate shifts in the fine chart.
        D=self.Q.T@np.roll(self.Q,1,axis=0)
        ii=[np.arange(count)];jj=[np.arange(count)];vv=[np.ones(count)]
        for k in range(3):
            for x in range(m):
                a=np.nonzero(xyz[:,k]==x)[0]
                for y in np.nonzero(abs(D[x])>1.e-13)[0]:
                    dest=self.ids[a]+(y-x)*strides[k]
                    loc=np.minimum(np.searchsorted(sorted_ids,dest),count-1)
                    ok=sorted_ids[loc]==dest
                    ii.append(a[ok]);jj.append(order[loc[ok]]);vv.append(np.full(ok.sum(),D[x,y]))
        self.H=coo_matrix((np.concatenate(vv),(np.concatenate(ii),np.concatenate(jj))),shape=(count,count)).tocsr()
        self.H.eliminate_zeros()
        self.HT=self.H.T.tocsr()
        self.factor=4*(m/L)**2
        c=np.zeros(count);c[:n**3]=1
        assert max(abs(self.H@c-4*c).max(),abs(self.HT@c-4*c).max())<1.e-10
    def lap(self,q):
        return self.factor*(np.r_[self.H@q[self.N:],self.HT@q[:self.N]]-4*q)
    def encode(self,q):
        return transform(q,self.Q.T)[...,self.index]
    def decode(self,q):
        dst=np.zeros(q.shape[:-1]+(2*(3*self.n)**3,),q.dtype)
        dst[...,self.index]=q
        return transform(dst,self.Q)
    def extend(self,q,y):
        # Preserve all old coefficients and insert exact zeros.
        pos=np.argsort(self.index);dest=pos[np.searchsorted(self.index[pos],y.index)]
        assert np.array_equal(self.index[dest],y.index)
        v=np.zeros(q.shape[:-1]+(2*self.N,),q.dtype)
        v[...,dest]=q
        return v
def validate():
    rng=np.random.default_rng(712)
    checks=[]
    for n,p in [(9,4),(11,6)]:
        m=3*n
        for ratio in [0,.34,1]:
            l=Links(n,p,rng.random((n,)*3)<ratio)
            a=rng.normal(size=2*l.N)
            x=l.lap(a);y=l.encode(lap(l.decode(a),m))
            err=np.linalg.norm(x-y)/np.linalg.norm(x)
            assert err<1.e-10
            checks.append(dict(n=n,p=p,sites=2*l.N,error=err,max_couplings=int(np.diff(l.H.indptr).max())))
    return checks
def integrate(fn,p=4,dt=.005,kind='wave',release='local',injection=0.):
    d=json.loads(fn.read_text());s=json.loads((fn.parent/'settings.json').read_text())
    n=s['n'];m=3*n;dist=front(n);launch=d['summary']['launch']
    if s['delay']==-3:dist=np.count_nonzero(np.indices((n,)*3)%3,axis=0)
    scales=np.interp(np.arange(round(s['duration']/dt)+1)*dt,np.arange(len(d['scales']))*s['dt'],d['scales'])
    full=2*m**3
    if kind=='wave':
        u=eigen(m)[0];mom=-1j*np.sqrt(k2)*u
    else:
        x=np.indices((m,)*3).reshape(3,-1).T
        center=[.23,.58,.32] if injection==0 else [0,0,0]
        r=(np.vstack([x,x+.25])/m-center+.5)%1-.5
        u=np.exp(-np.sum(np.sin(np.pi*r)**2,axis=1)/(.16*np.pi)**2)
        u-=u.mean();mom=0*u
    src=np.stack([u,mom]);amp=np.linalg.norm(u)
    def rk(q,a,b,op):
        def rhs(x,h):return np.stack([x[1]/h**3,h*op(x[0])])
        h=(a+b)/2
        v=rhs(q,a);w=rhs(q+v*dt/2,h);z=rhs(q+w*dt/2,h);j=rhs(q+dt*z,b)
        return q+dt/6*(v+2*w+2*z+j)
    rows=[];events=[];begin=time.perf_counter();prev=0
    l=Links(n,p,np.zeros_like(dist,bool))
    q=np.zeros((2,2*l.N),src.dtype);ref=0*src
    f=np.array([1.+0j,-1j*np.sqrt(k2)])
    for j,h in enumerate(scales):
        t=j*dt
        if j and t>injection+1e-9:
            q=rk(q,scales[j-1],h,l.lap)
            ref=rk(ref,scales[j-1],h,lambda v:lap(v,m))
            f=rk(f,scales[j-1],h,lambda v:-k2*v)
        count=sum(x['t']<=t+1e-9 for x in d['moves']) if release=='local' else 0
        if count>prev:
            move=d['moves'][count-1]
            mask=(dist<=move['radius']) if 'radius' in move else dist*s['delay']<=move['t']-launch+1.e-8
            old=l;l=Links(n,p,mask);prev=count
            assert 2*l.N==d['moves'][count-1]['sites']
            before=q;q=l.extend(before,old)
            events.append(dict(t=t,sites=2*l.N,jump=abs(np.linalg.norm(before)-np.linalg.norm(q))))
        if abs(t-injection)<1e-9:
            q=l.encode(src)
            ref=l.decode(q) if injection==0 else src
            initial=np.linalg.norm(l.decode(q[0])-u)/amp
        if t+1e-9>=injection and (j%round(.025/dt)==0 or j==len(scales)-1):
            x=l.decode(q[0])
            y=dict(t=t,sites=len(q[0]),difference=np.linalg.norm(x-ref[0])/amp,
                    charge=abs(q[1].reshape(2,-1)[:,:n**3].sum())/np.sqrt(27)/2/n**3/np.sqrt(k2))
            if kind=='wave':y.update(field=np.linalg.norm(x-f[0]*u)/(amp*abs(f[0])))
            rows.append(y)
    summary=dict(n=n,source=fn.parent.name,dt=dt,p=p,kind=kind,release=release,injection=injection,initial=initial,end=rows[-1],
        peak=max(y['difference'] for y in rows),peak_charge=max(y['charge'] for y in rows),
        peak_field=max(y.get('field',0) for y in rows),seconds=time.perf_counter()-begin)
    print(summary,flush=True)
    return dict(summary=summary,events=events,rows=rows)
if __name__=='__main__':
    out=output('active');save(out/'checks.json',validate())
    for i,arg in enumerate(sys.argv[1:]):
        name,p,k,release,when=arg.split(',')
        save(out/f'case{i}.json',integrate(base/name/'results.json',int(p),kind=k,release=release,injection=float(when)))
