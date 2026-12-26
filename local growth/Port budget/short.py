"""Geometric conductance correction and transfer using actual graph hops."""
from tile import *
@lru_cache(None)
def balance(r):
    tile=Mesh(stage(3,r));n=3
    b=template(r)[0]
    w=weights(tile,b)
    for step in range(7):
        H,c=flux(tile,w)
        if abs(H-np.eye(3)).max()<5e-13:break
        N=tile.N
        x=np.vstack([tile.x,tile.y])+c
        u=relative(x[tile.links]-x[N:,None,:],n).reshape(-1,3)@F.T
        # dH / d log w_e at the harmonic solution
        J=(4*w.ravel()[:,None,None]/tile.vol.sum()*u[:,:,None]*u[:,None,:]).reshape(-1,9).T
        v=np.linalg.lstsq(J,(np.eye(3)-H).ravel(),rcond=1e-10)[0]
        w*=np.exp(v.reshape(w.shape))
    assert abs(H-np.eye(3)).max()<5e-12
    return w,c
class Grid(Nodes):
    def __init__(self,n,r):
        super().__init__(n,r,'harmonic')
        w,c=balance(r)
        self.w=w[self.rep[self.N:]-len(w)]
        self.pos=self.raw+c[self.rep]
        self.rate=np.r_[self.w.ravel()[self.rev].sum(1),self.w.sum(1)]*self.factor
def origin(g,h):
    parent=h.parent
    p=g.anchor[parent]+np.where(g.fine[g.anchor[parent]],h.sub,0)
    return np.r_[p,p+g.N]
def local(g,h,k=1,d=1):
    # Each survivor and old parent gathers a ball of data before a split.
    assert g.n==h.n
    ref=h.order[:,0];roots=origin(g,h)[ref]
    sel=[]
    for root in roots:
        v={root}
        for _ in range(k):
            v.update(g.adj[list(v)].ravel().tolist())
        sel.append(list(sorted(v)))
    # Split into batches with equal neighbourhood size.
    dim=np.array([len(a) for a in sel])
    z=[];p=[];q=[];peak=0
    tg=np.indices((g.n,)*3).reshape(3,-1).T[np.tile(g.parent,2)]
    th=np.indices((g.n,)*3).reshape(3,-1).T[np.tile(h.parent,2)]
    for count in np.unique(dim):
        rows=np.flatnonzero(dim==count);x=ref[rows];idx=np.array([sel[j] for j in rows])
        R=relative(g.pos[idx]-h.pos[x,None,:],g.n)@F.T
        w=1/(.07+np.sum(R*R,axis=2))
        X=np.stack([np.prod(R[:,:,list(items)],axis=2) for j in range(d+1)
                for items in combinations_with_replacement(range(3),j)],axis=-1)
        s=np.linalg.pinv(w[:,:,None]*X,rcond=.005)[:,0]*w
        s/=s.sum(1)[:,None]
        peak=max(peak,float(abs(s).max()))
        dx=th[h.order[rows]]-th[x,None,:]
        code=((tg[idx][:,None,:,:]+dx[:,:,None,:])%g.n)@np.array([g.n*g.n,g.n,1])
        col=g.anchor[code]+g.sub[idx%g.N][:,None,:]+(idx>=g.N)[:,None,:]*g.N
        z.append(np.broadcast_to(s[:,None,:],col.shape).ravel())
        q.append(col.ravel());p.append(np.broadcast_to(h.order[rows,:,None],col.shape).ravel())
    T=coo_matrix((np.concatenate(z),(np.concatenate(p),np.concatenate(q))),shape=(2*h.N,2*g.N)).tocsr()
    assert abs(T.sum(1).A1-1).max()<1e-8
    return T
class Trial(Test):
    def __init__(self,n=9,k=1,d=1):
        self.n=n
        run=getrun();self.moves=[r['t'] for r in run['moves']]
        self.scales=np.array(run['scales'])
        self.mesh=[Grid(n,r) for r in range(-1,4)]
        self.T=[local(g,h,k,d) for g,h in zip(self.mesh,self.mesh[1:])]
axes=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,1,1),(1,-1,0)]
if __name__=='__main__':
    out=folder('hops')
    for k,d in [(1,1),(2,2),(3,2)]:
        t=Trial(k=k,d=d)
        print(k,d,[np.max(abs(T.data)) for T in t.T],flush=True)
        data=[]
        for n in [9,18,30,45,60]:
            row=[Beam(t,ax,n).solve() for ax in axes];data+=row
            print(n,' '.join('%.3f'%v['end'] for v in row),flush=True)
        save(out/f'k{k}.json',data)
