"""Replicate Claude's small-web 40-origin draw, and check owner ordering and the graph independently."""
from through import *
job=m.limit()
m.gate()
rng=np.random.default_rng(1)
for t in [200000,180000]:
    f=m.root/'ordinary3_Opposite32k01/paths'/f'block_{t:08d}/1.npz'
    with np.load(f) as q:
        z=q['p'];g=z[:,6:11].astype('i4');v=z[:,1:6];times=q['v'][:,1]%40
    tm=times[v];layer=np.full(len(g),-1)
    S=np.zeros((len(g),4),np.int32)
    for k in range(5):
        idx=[b for b in range(5) if b!=k]
        ok=(tm[:,idx]==tm[:,idx[:1]]).all(1)&(tm[:,k]==(tm[:,idx[0]]+1)%40)
        layer[ok]=tm[ok,idx[0]];S[ok]=np.sort(v[ok][:,idx],axis=1)
    n=np.bincount(layer[layer>=0],minlength=40)
    O=np.zeros(40,'i8');np.maximum.at(O,times,np.bincount(v.ravel()))
    def forty(g,targets,pick):
        # Independent unweighted sparse BFS for Claude's original 40 origins.
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import breadth_first_order
        k=len(targets)
        hist=np.zeros(1024,'i8')
        a=csr_matrix((np.ones(g.size,'i1'),g.ravel(),np.arange(0,g.size+1,g.shape[1],dtype='i4')),shape=(len(g),len(g)))
        dist=np.zeros(len(g),'i4')
        for j in pick:
            src=targets[j]
            order,parents=breadth_first_order(a,src,directed=True,return_predecessors=True)
            assert len(order)==len(g)
            # Pointer doubling from the BFS predecessor tree
            parents[src]=src
            dist.fill(1);dist[src]=0
            for _ in range(12):
                dist+=dist[parents]
                parents=parents[parents]
                if np.all(parents==src):break
            assert np.all(parents==src) and dist.max()<1024
            h=np.bincount(dist[targets]);hist[:len(h)]+=h
        hist[0]=0
        return hist[:np.flatnonzero(hist)[-1]+1]
    out={}
    for j in np.flatnonzero(20*n>=7*n.max()):
        m.gate()
        c0=np.flatnonzero(layer==j)
        pick=rng.choice(len(c0),40,replace=False)
        a=forty(near(S[c0]),np.arange(len(c0)),pick)
        b=forty(g,c0,pick)
        out[int(j)]=[a,b]
    ratios=np.full((40,2),np.nan)
    for j,(a,b) in out.items():
        for l,h in enumerate([a,b]):
            assert sum(h)==40*(n[j]-1)
            cs=np.cumsum(h)/h.sum();k=np.searchsorted(cs,.9)
            ratios[j,l]=(k-.5+(.9-cs[k-1])/(cs[k]-cs[k-1]))/np.cbrt(n[j])
    ok=np.isfinite(ratios[:,0]);ok &= np.roll(ok,-1)&np.roll(ok,1)
    def alt(z):
        u=np.log(z)
        return 100*((u-.5*(np.roll(u,1,axis=0)+np.roll(u,-1,axis=0)))*((-1.)**np.arange(40))[:,None])[ok].mean(0)
    pair=np.sign(alt(O[:,None]))*alt(ratios)
    print(t,pair,'MiB',m.mem(),flush=True)
    assert np.allclose(pair,([2,-2.7] if t==200000 else [8.8,.1]),atol=.051)
