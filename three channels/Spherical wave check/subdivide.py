from audit import *
from collections import deque
def peel(X,T,return_mesh=False):
    cells=set(map(tuple,T.tolist()))
    n=len(X)
    at=[set() for _ in X]
    for c in cells:
        for v in c:at[v].add(c)
    q=deque(i for i in range(n) if len(at[i])==4)
    removed=[];nbrs=[]
    while q:
        v=q.popleft()
        if len(at[v])!=4:continue
        other=tuple(sorted(set.union(*(set(t) for t in at[v]))-{v}))
        assert len(other)==4
        if other in cells:continue
        for c in list(at[v]):
            cells.remove(c)
            for w in c:at[w].remove(c)
        cells.add(other)
        for w in other:
            at[w].add(other)
            if len(at[w])==4:q.append(w)
        removed.append(v);nbrs.append(other)
    left=np.asarray(sorted(cells))
    nv=len(np.unique(left))
    assert nv+len(removed)==n
    ne=len(edges(left)[0]);ne0=len(edges(T)[0])
    assert ne0-ne==4*len(removed) and len(T)-len(left)==3*len(removed)
    if return_mesh:
        ids=np.unique(left)
        return ids,np.searchsorted(ids,left)
    minrel=1.
    if len(removed):
        x=X[removed];y=X[nbrs]
        c=np.einsum('ij,ikj->ik',x,y)
        a=-np.einsum('pij,bj,bki->bkp',J[0],x,y)/(2-2*c[:,:,None])
        D=np.concatenate([a,np.full(c.shape+(1,),.5)],axis=2)
        s=np.linalg.svd
        z=s(D,compute_uv=False);minrel=float((z[:,-1]/z[:,0]).min())
    return dict(removed=len(removed),remaining=nv,edges=ne,tets=len(left),g2=ne-4*nv+10,
        minrel=minrel,vertex_share=nv/n,edge_share=ne/ne0,tet_share=len(left)/len(T))
def subdivide(deep):
    X,T=unit600()
    v=list(X);cells=list(T)
    rng=np.random.default_rng(829);o=rng.permutation(len(T)) if not deep else None
    for k in range(320):
        i=rng.integers(len(cells)) if deep else o[k]
        c=cells[i]
        y=np.array([v[j] for j in c]).mean(0)
        vi=len(v);v.append(y/np.linalg.norm(y))
        new=[np.r_[f,vi] for f in itertools.combinations(c,3)]
        cells[i]=new[0];cells.extend(new[1:])
    return np.array(v),np.array(cells,dtype=int)
def controls():
    ref=np.asarray(json.loads((here/'controls.json').read_bytes())['stats']['response'])
    for deep in (False,True):
        guard.gate()
        x,T=subdivide(deep);X,E,stats=chart(T)
        for mode,y in [('given',x),('recovered',X)]:
            g=topology(y,T,E);r=response(y,E)
            gain=r['response']/ref
            z=dict(deep=deep,mode=mode,coords=g,stats=r,peel=peel(y,T),spectrum=stats,
              minresp=min(gain),raw_error=np.max(abs(gain*np.sqrt(len(E)/720)-1)))
            print(deep,mode,g['degree'][0],g['inverted'],z['minresp'],z['raw_error'],r['condition'],guard.mem(),flush=True)
            if mode=='given':
                assert abs(g['degree'][0])==1 and g['inverted']==0 and z['raw_error']<1e-6
            put(here/f'control_{mode}_{int(deep)}.json',z)
def main():
    controls()
    rows=[]
    for sw in times:
        for pid in pids:
            guard.gate();ts,_,info=get(pid,sw)
            for k,T in enumerate(ts):
                X,E,d=chart(T)
                v=peel(X,T)
                assert v['g2']==d['g2']
                rows.append(dict(**info,k=k,**v))
    for k in ('remaining','edges','tets','minrel','vertex_share','edge_share','tet_share'):
        print(k,np.percentile([r[k] for r in rows],[0,50,100]))
    put(here/'peeling.json',rows)
if __name__=='__main__':
    job=guard.limit()
    main()
