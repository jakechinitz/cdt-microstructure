"""Execute actual repeated one-port messages on irregular scalar data.
At each old site compute endpoint moments. Propagate two local affine
descriptions on the new graph to the just-created sites of the same owner."""
from hold import *
def displacement(g):
    if hasattr(g,'unit'):return g.unit
    return relative(g.pos[g.adj]-g.pos[:,None],g.n)@F.T
def sums(g,x,K,comm=lambda u:u):
    # recv[u,j] is a message via port j of u. The four entries represent
    # the sum of endpoint values and its three first spatial moments.
    edge=displacement(g)
    rev=np.vstack([g.rev+4*g.N,np.argsort(g.rev.ravel()).reshape(g.N,4)])
    assert np.array_equal(rev//4,g.adj)
    r=np.zeros((len(x),4,4));r[:,:,0]=comm(x[g.adj])
    total=np.zeros((len(x),3))
    for h in range(K):
        r[:,:,1:]+=edge*r[:,:,0,None]
        a=r.sum(axis=1)
        total+=a[:,1:]
        if h+1<K:r=comm((a[:,None,:]-r).reshape(-1,4)[rev])
    return total
def hardware(g,h,k=4):
    # geometry-only calibration, one inverse and first moment per site
    ix=ring(g,k)
    R=relative(g.pos[ix]-g.pos[g.order[:,0],None,:],g.n)@F.T
    C=np.linalg.inv(R.swapaxes(1,2)@R)
    b=R.sum(axis=1)
    roots=origin(g,h)
    where=np.flatnonzero((h.sub==0)&h.fine&~g.fine[roots[:h.N]])
    assert np.all(h.links[where,0]==where)
    # Two roots exchange across their common link, then broadcast one
    # joint payload down a spanning tree in each block of 54 new sites.
    label=h.parent
    existing=np.flatnonzero(g.fine[roots[:h.N]]|~h.fine)
    tree=[];visited=np.zeros(2*h.N,bool)
    visited[np.r_[where,where+h.N,existing,existing+h.N]]=True
    while not visited.all():
        dst=np.flatnonzero(~visited)
        a=h.adj[dst];ok=visited[a]&(label[dst%h.N,None]==label[a%h.N])
        use=ok.any(axis=1);assert use.any()
        send=a[use,ok[use].argmax(axis=1)]
        tree.append((dst[use],send));visited[dst[use]]=True
    return C,b,roots,where,tree
def dispatch(g,h,x,hw,comm=lambda v:v):
    C,b,roots,where,tree=hw[:5]
    # x shape (2, sites), real field and canonical momentum.
    info=[]
    for u in x:
        m=sums(g,u,4,comm)
        slope=np.einsum('nij,nj->ni',C[g.rep],m-b[g.rep]*u[:,None])
        info.append(np.column_stack([u,slope]))
    data=np.stack(info,axis=1)
    # Carry the separate A and B payloads to their children.
    # Across both fields, exchange eight words, then pipeline sixteen.
    pay=np.empty((2*h.N,2,2,4))
    pay[where,0]=data[roots[where]]
    pay[where+h.N,1]=data[roots[where+h.N]]
    pay[where,1]=comm(pay[where+h.N,1]);pay[where+h.N,0]=comm(pay[where,0])
    for dst,src in tree:pay[dst]=comm(pay[src])
    out=data[roots].copy()
    for dst,_ in tree:out[dst]=pay[dst,dst//h.N]
    delta=hw[5] if len(hw)>5 else relative(h.pos-g.pos[roots],g.n)@F.T
    return (out[:,:,0]+(out[:,:,1:]*delta[:,None]).sum(2)).T
def gates(t):
    rng=np.random.default_rng(77);records=[]
    for i,(g,h,T) in enumerate(zip(t.mesh,t.mesh[1:],t.T)):
        hw=hardware(g,h)
        x=rng.normal(size=(2,g.N*2));ref=(T@x.T).T
        v=dispatch(g,h,x,hw);error=abs(v-ref).max()
        depth=len(hw[-1]);res=dict(stage=i,depth=depth,old=26,new=8+15+depth,
            max_error=error,relative=np.linalg.norm(v-ref)/np.linalg.norm(ref),
            max_gain=abs(T.data).max(),worst_absolute_sum=abs(T).sum(axis=1).max())
        print(res,flush=True)
        assert error<1e-8
        records.append(res)
    return records
if __name__=='__main__':
    out=folder('dispatch');t=Moment(kind='delta')
    save(out/'checks.json',gates(t))
