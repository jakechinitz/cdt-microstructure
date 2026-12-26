"""Four-port transfer. Estimate slopes from endpoint moments on directed
nonbacktracking walks of up to four hops. No target wave enters the fit."""
from short import *
from scipy.sparse.csgraph import shortest_path
def ring(g,K):
    src=g.order[:,0]
    v=src[:,None];u=v
    ends=[]
    for k in range(K):
        w=g.adj[v]
        if k:w=w[w!=u[:,:,None]].reshape(len(src),-1,3)
        u=np.repeat(v,w.shape[2],axis=1);v=w.reshape(len(src),-1)
        ends.append(v)
    return np.hstack(ends)
def slopes(g,h,k,kind):
    y=ring(g,k)
    old=g.order[:,0]
    R=relative(g.pos[y]-g.pos[old,None],g.n)@F.T
    X=np.concatenate([np.ones_like(R[:,:,:1]),R],axis=2)
    W=np.linalg.pinv(X,rcond=1.e-8)
    idx=np.column_stack([old,y])
    coeff=np.zeros((len(old),4,idx.shape[1]))
    if kind=='fit':coeff[:,:,1:]=W
    if kind=='anchor':
        coeff[:,:,1:]=W
        coeff[:,0,1:]=0;coeff[:,0,0]=1
    if kind in ('delta','cut'):
        coeff[:,1:,1:]=np.linalg.pinv(R,rcond=.05 if kind=='cut' else 1.e-8)
        coeff[:,1:,0]=-coeff[:,1:,1:].sum(2)
        coeff[:,0,0]=1
    tg=np.indices((g.n,)*3).reshape(3,-1).T[np.tile(g.parent,2)]
    th=np.indices((g.n,)*3).reshape(3,-1).T[np.tile(h.parent,2)]
    ref=h.order[:,0];root=origin(g,h)[ref];cl=g.rep[root]
    rel=relative(h.pos[ref]-g.pos[root],g.n)@F.T
    s=np.einsum('ab,abc->ac',np.column_stack([np.ones(len(root)),rel]),coeff[cl])
    ix=idx[cl]
    dx=th[h.order]-tg[old[cl],None,:]
    code=((tg[ix][:,None,:,:]+dx[:,:,None,:])%g.n)@np.array([g.n*g.n,g.n,1])
    col=g.anchor[code]+g.sub[ix%g.N][:,None,:]+(ix>=g.N)[:,None,:]*g.N
    T=coo_matrix((np.broadcast_to(s[:,None,:],col.shape).ravel(),(np.broadcast_to(h.order[:,:,None],col.shape).ravel(),col.ravel())),shape=(2*h.N,2*g.N)).tocsr()
    T.eliminate_zeros()
    assert abs(T.sum(1).A1-1).max()<1.e-9
    return T
class Moment(Test):
    def __init__(self,n=9,k=4,kind='anchor'):
        self.n=n;run=getrun()
        self.moves=[x['t'] for x in run['moves']];self.scales=np.array(run['scales'])
        self.mesh=[Grid(n,r) for r in range(-1,4)]
        self.T=[slopes(g,h,k,kind) for g,h in zip(self.mesh,self.mesh[1:])]
if __name__=='__main__':
    out=folder('moments')
    for kind in ['anchor','fit','delta']:
        t=Moment(kind=kind);data=[]
        print(kind,[abs(T.data).max() for T in t.T],flush=True)
        for n in [9,30,45,60]:
            row=[Beam(t,ax,n).solve() for ax in axes];data+=row
            print(n,' '.join('%.3f'%v['end'] for v in row),flush=True)
        save(out/f'{kind}.json',data)
