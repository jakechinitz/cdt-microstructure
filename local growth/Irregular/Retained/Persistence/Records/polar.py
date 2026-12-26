"""Small explicit real operator test. No rounded arithmetic or time propagation."""
from amplitude import *
from scipy.sparse.csgraph import shortest_path
def dense(a,g):
    n=a.n
    # walk repetitions in the actual transfer
    J=a.adj;N=len(J);start=np.arange(N)[:,None]
    prev=np.repeat(start,4,axis=1)
    b=J.copy()
    walks=[b]
    for k in range(3):
        c=J[b]
        new=c[c!=prev[:,:,None]].reshape(N,-1)
        prev=np.repeat(b,3,axis=1);b=new;walks.append(b)
    paths=np.concatenate(walks,axis=1)
    dx=a.pos[paths]-a.pos[:,None,:]
    dx-=n*np.rint(dx/n)
    slopes=np.linalg.solve(dx.transpose(0,2,1)@dx+4*np.eye(3),dx.transpose(0,2,1))
    base=a.anchor[g.parent]+g.sub*a.mask.ravel()[g.parent]
    owner=np.r_[base,base+a.N]
    dr=g.pos-a.pos[owner];dr-=n*np.rint(dr/n)
    P=np.zeros((len(owner),N))
    ids=np.arange(len(owner))
    values=np.einsum('ni,nij->nj',dr,slopes[owner])
    np.add.at(P,(ids[:,None],paths[owner]),values)
    P[ids,owner]+=1-values.sum(1)
    x=np.random.default_rng(12).normal(size=(2,N))
    y=shift(x,gradients(a.adj,a.pos,x,a.n,4.),a.pos,g.pos,a.anchor,a.mask.ravel(),g.parent,g.sub,g.n,a.N,g.N)
    assert np.max(np.abs(y-x@P.T))<1.e-12
    _,_,A=mixing(g)
    for _ in range(4):P=A@P
    return np.sqrt(g.vol[:,None]/a.vol[None,:])*P

def check(rule):
    n=7;op=Update(coeff())
    a=op(np.zeros((n,)*3,bool),settings);m=next(fronts(n,1201,rule));g=op(m,settings)
    T=dense(a,g);u,s,v=np.linalg.svd(T,full_matrices=False)
    Q=u@v
    x=np.sqrt(a.vol/a.vol.sum());y=np.sqrt(g.vol/g.vol.sum())
    assert np.max(abs(T@x-y))<1.e-12
    absent=(T==0)
    # A second, constrained nearest isometry pins the constant. Remove
    # x from the input and y from the output before taking the polar.
    B=T-np.outer(y,y@T)
    left,w,right=np.linalg.svd(B,full_matrices=False)
    assert w[-1]<1e-10 and w[-2]>1e-10
    C=left[:,:-1]@right[:-1]+np.outer(y,x)
    info=dict(old=T.shape[1],new=T.shape[0],min_s=s[-1],max_s=s[0],above=int((s>1+1.e-10).sum()),zeros=absent.mean())
    for key,G in [('polar',Q),('pinned',C)]:
        info[key]=dict(orth=np.max(abs(G.T@G-np.eye(len(x)))),constant=np.linalg.norm(G@x-y),
            added_share=np.linalg.norm(G[absent])**2/len(x),added_entries=int((abs(G[absent])>1e-10).sum()),
            largest_added=abs(G[absent]).max())
    return info
if __name__=='__main__':
    o=dest('polar')
    for r in ('threshold','seed'):
        d=check(r);print(d,flush=True);save(o/(r+'.json'),d)
