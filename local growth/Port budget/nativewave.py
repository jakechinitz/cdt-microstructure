from speed import *
from scipy.spatial import cKDTree
from scipy.sparse import diags
from itertools import combinations_with_replacement
@lru_cache(None)
def template(r):
    b,_,corr=fit(r);tile=Mesh(stage(3,r))
    return b,corr,tile.anchor,tile.N
class Nodes(Mesh):
    def __init__(self,n,r,mode):
        super().__init__(stage(n,r));self.r=r
        b,corr,anc,N=template(r)
        self.b=b if mode!='bare' else np.ones(2)
        self.w=weights(self,self.b)
        self.raw=np.vstack([self.x,self.y])
        self.tile=np.indices((n,)*3).reshape(3,-1).T[self.parent]%3@np.array([9,3,1])
        ix=anc[self.tile]+self.sub
        self.rep=np.r_[ix,ix+N]
        self.pos=self.raw.copy()
        if mode in ('harmonic','mass','local'):self.pos+=corr[self.rep]
        if mode in ('mass','local'):
            edge=relative(self.pos[self.links]-self.pos[self.N:,None,:],n)@F.T
            mu=self.w*np.sum(edge**2,axis=-1)
            self.vol=(2./3)*np.r_[mu.ravel()[self.rev].sum(1),mu.sum(1)]
            self.vol*=2*n**3/self.vol.sum()
        self.ref=np.flatnonzero(np.all(np.floor(self.raw+1.e-6)<3,axis=1))
        self.order=np.argsort(self.rep,kind='stable').reshape(2*N,-1)
        self.adj=np.vstack([self.back+self.N,self.links])
        self.K=4*(n/L)**2
        self.factor=self.K/self.vol
        self.rate=np.r_[self.w.ravel()[self.rev].sum(1),self.w.sum(1)]*self.factor
        assert abs(self.lap(np.ones(2*self.N))).max()<1.e-9
    def lap(self,q):
        x=(q[self.links]-q[self.N:,None])*self.w
        return self.factor*np.r_[-x.ravel()[self.rev].sum(axis=1),x.sum(axis=1)]
    def stable(self):
        # spectral radius of negative graph Laplacian. Bipartite alternating mode.
        u=np.r_[np.ones(self.N),-np.ones(self.N)]
        for _ in range(60):
            v=-self.lap(u);u=v/max(abs(v))
        return 2/np.sqrt(max(abs(v)))
def relative(x,n):return (x+n/2)%n-n/2
def interpolate(g,h,d=2,K=22):
    # Local polynomial interpolation at displaced sample points using nearby old sites.
    # Count-nearest in primitive coordinates, radial weighting in Cartesian coordinates.
    n=g.n;ref=h.order[:,0]
    tree=cKDTree(g.raw%n,boxsize=n)
    _,idx=tree.query(h.raw[ref]%n,k=K)
    R=relative(g.pos[idx]-h.pos[ref,None,:],n)@F.T
    weights=np.sqrt(g.vol[idx])/(.12+np.sum(R*R,axis=-1))
    X=np.stack([np.prod(R[:,:,list(items)],axis=2) for j in range(d+1)
       for items in combinations_with_replacement(range(3),j)],axis=-1)
    mat=np.linalg.pinv(weights[:,:,None]*X,rcond=1.e-2)[:,0]*weights
    mat/=mat.sum(1)[:,None]
    # lift candidate lists by periodic translations of the three-wide tile
    sh=(h.parent[h.order%h.N])
    delta=relative(h.raw[h.order]-h.raw[ref,None,:],n).round().astype(int)
    assert (delta%3==0).all()
    roots=g.parent[idx%g.N]
    co=np.stack(np.unravel_index(roots,(n,n,n)),axis=-1)
    code=((co[:,None,:,:]+delta[:,:,None,:])%n)@np.array([n*n,n,1])
    labels=g.anchor[code]+g.sub[idx%g.N][:,None,:]+(idx>=g.N)[:,None,:]*g.N
    vals=np.broadcast_to(mat[:,None,:],labels.shape)
    T=coo_matrix((vals.ravel(),(np.broadcast_to(h.order[:,:,None],labels.shape).ravel(),labels.ravel())),shape=(2*h.N,2*g.N)).tocsr()
    return T
class Test:
    def __init__(self,n=9,mode='harmonic',d=2,k=22):
        self.n=n;self.mode=mode;self.d=d;self.k=k
        run=getrun();self.moves=[r['t'] for r in run['moves']]
        self.scales=np.array(run['scales'])
        self.mesh=[Nodes(n,r,mode) for r in range(-1,4)]
        self.T=[interpolate(g,h,d,k) for g,h in zip(self.mesh,self.mesh[1:])]
    def a(self,t):return np.interp(t,np.arange(len(self.scales))*.01,self.scales)
    def test(self,axis=(1,0,0),scale=1.,fix=False):
        g=self.mesh[0];dt=.005
        k=np.array(axis)*2*np.pi/self.n
        alpha=1+np.exp(-1j*k).sum()
        om=np.linalg.norm(np.linalg.solve(F.T,k))*self.n/L
        a=np.exp(1j*g.x@k)
        q=np.r_[a,a*alpha.conjugate()/abs(alpha)]
        p=-1j*om*q
        target=1.;v=-1j*om
        rows=[];stage=0
        steps=[round(t/dt) for t in self.moves]+[210]
        for j in range(211):
            t=j*dt
            if j:
                # Staggered update with half steps combined between transfers.
                lo=self.a(t-dt);hi=self.a(t);mid=self.a(t-dt/2)
                p=p+.5*dt*lo*g.lap(q);v=v-.5*dt*lo*om**2*target
                q=q+dt*p/mid**3;target=target+dt*v/mid**3
                p=p+.5*dt*hi*g.lap(q);v=v-.5*dt*hi*om**2*target
            if j==steps[stage] and stage<4:
                h=self.mesh[stage+1];T=self.T[stage]
                x=T@q;y=T@p
                if fix:y+=(g.vol@p-h.vol@y)/h.vol.sum()
                q,p=x,y;g=h;stage+=1
            if j%5==0 or j in steps:
                f=np.exp(1j*g.pos@k)
                error=np.sqrt(g.vol@abs(q-target*f)**2/g.vol.sum())/abs(target)
                rows.append(dict(t=t,field=error,phase=np.angle((g.vol*f.conj())@q/target),charge=abs(g.vol@p)/g.vol.sum()/om))
        return dict(axis=axis,peak=max(r['field'] for r in rows),end=rows[-1],rows=rows)
if __name__=='__main__':
    out=folder('test')
    for mode in ['bare','weights','harmonic']:
        for d,K in [(2,28),(3,48)]:
            s=Test(9,mode,d,K)
            x=s.test()
            print(mode,d,K,x['peak'],x['end'],flush=True)
            save(out/(mode+str(d)+'.json'),x)
