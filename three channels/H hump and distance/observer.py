import scan as a
from scan import m,np,Path,json,c,hashlib,time
import obsread,analyze
if __name__=='__main__':job=m.limit()
assert hashlib.sha256(Path("OBSERVER_PLAN.md").read_bytes()).hexdigest()=='bb91410593e4955ea07fdcefafbdf0f32ace1097ce7d3bca79e24231e8054714'
lib=c.CDLL(str(Path('observer.dll').resolve()))
i,p=c.c_int,c.c_void_p
lib.balls.argtypes=[i,p,i,p,i,p,p,p]
lib.nearpeak.argtypes=[i,p,p,p,p,p]
lib.arrows.argtypes=[i,p,p,p,i,p,p,i,p,p,p]
def ptr(x):
    assert x.dtype==np.int32 and x.flags.c_contiguous
    return x.ctypes.data
def ints(z):
    return np.ascontiguousarray(z,dtype='i4')
def init(v,t,K):
    times=t[v]
    lo=times.min(1);hi=times.max(1)
    slab=ints(np.where(hi-lo>1,hi,lo))
    bot=times==slab[:,None]
    assert (bot|(times==((slab+1)%K)[:,None])).all()
    nb=ints(bot.sum(1));assert min(nb)>0 and max(nb)<5
    rank=ints(4*slab+4-nb)
    cnt=np.bincount(slab,minlength=K);assert min(cnt)>0
    deg=np.bincount(v.ravel(),minlength=len(t))
    leaders=np.lexsort((np.arange(len(t)),-deg,t))[np.cumsum(np.bincount(t))-np.bincount(t)]
    touch=ints((v==leaders[slab,None]).any(1))
    return slab,nb,rank,cnt,deg[leaders],touch
def arcgraph(g,r,K,strict):
    diff=(r[g]-r[:,None]+4*K)%(4*K)
    assert np.isin(diff,[0,1,4*K-1]).all()
    include=(diff==1) if strict else (diff<=1)
    out=g.copy()
    out[~include]=len(g)
    out.sort(axis=1);out[out==len(g)]=-1
    return out,include.sum(1)
def calc(g,v,t,K,seed,num=384,verify=False,starts=None):
    n=len(g); assert (g>=0).all() and (g<n).all()
    slab,nb,rank,cnt,O,touch=init(v,t,K)
    ok=np.flatnonzero(5*cnt[slab]>=4*cnt.max())
    s=ints(np.random.default_rng(seed).choice(ok,num,replace=False) if starts is None else starts)
    assert len(s)==num and np.isin(s,ok).all()
    dist=np.empty(n,'i4');q=np.empty_like(dist)
    miss=lib.nearpeak(n,ptr(g),ptr(slab),ptr(touch),ptr(dist),ptr(q))
    assert miss==0,miss
    ans=dict(n=n,O=O,cnt=cnt,origin=s,layer=slab[s],near=dist[s],nb=nb[s],touch=touch[s])
    # Renumber, checking all reciprocal links and preserving original identities.
    ix=np.full(n,-1,'i4');adj=np.empty_like(g)
    assert m.lib.order(n,ptr(g),ptr(q),ptr(ix),ptr(adj))==n
    assert np.array_equal(ix[q],np.arange(n))
    nr=rank[q]; src=ix[s]; seen=np.empty(n,'i4')
    for kind in ('dual','strict','level'):
        m.gate()
        if kind=='dual':A=adj
        else:
            A,degree=arcgraph(adj,nr,K,kind=='strict')
            ans[kind+'_degree']=degree[src]
        cap=2*K-1 if kind!='dual' else 4*K
        step=cap if kind=='strict' else min(cap,20 if kind=='dual' else 32)
        while True:
            b=np.empty((num,step+1),'i4')
            assert lib.balls(n,ptr(A),num,ptr(src),step,ptr(seen),ptr(q),ptr(b))==0
            assert (np.diff(b,axis=1)>=0).all() and b.max()<=n
            if step==cap or all(np.median(np.log(x[:,-1]))>=np.log(.1*n) for x in [b,b[:96]]):break
            step=min(cap,step+max(6,step//3))
        ans[kind]=b
        del A
    del adj,nr,seen
    m.gate()
    # Restrict to timelike vertex edges. Order all lower vertices before upper vertices.
    off=ints(np.r_[0,np.cumsum(cnt)])
    order=slab.argsort(kind='stable'); ix[order]=np.arange(n,dtype='i4')
    stack=v[order];lower=slab[order]
    upper=t[stack]!=lower[:,None]
    ordered=ints(np.take_along_axis(stack,upper.argsort(axis=1,kind='stable'),axis=1))
    assert np.array_equal(t[ordered]==lower[:,None],np.arange(5)[None,:]<nb[order,None])
    del stack,upper
    steps=K//2-1
    anyhit=np.empty((num,steps+1),'i4');allhit=np.empty_like(anyhit)
    src=ix[s];hit=np.zeros(len(t),'i4');ns=nb[order]
    assert lib.arrows(K,ptr(off),ptr(ordered),ptr(ns),num,ptr(src),ptr(ans['layer']),steps,ptr(hit),ptr(anyhit),ptr(allhit))==0
    assert np.all(anyhit>=allhit) and np.max(anyhit)<=n and np.all(np.diff(anyhit,axis=1)>0) and np.all(np.diff(allhit,axis=1)>=0)
    ans['arrows']=anyhit;ans['alllower']=allhit
    if verify: independent(g,v,t,K,ans,slab,rank,touch,verify)
    return ans

def independent(g,v,t,K,r,slab,rank,touch,num):
    # Separate reference via sparse BFS and vertex-set updates.
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import breadth_first_order
    n=len(g); diff=(rank[g].astype(int)-rank[:,None]+4*K)%(4*K)
    for kind in ('dual','strict','level'):
        inc={'dual':np.ones_like(g,bool),'strict':diff==1,'level':diff<=1}[kind]
        mat=csr_matrix((np.ones(inc.sum(),'i1'),g[inc],ints(np.r_[0,np.cumsum(inc.sum(1))])),shape=(n,n))
        for j,s in enumerate(r['origin'][:num]):
            o,w=breadth_first_order(mat,s,directed=True)
            ds=np.ones(n,'i4');ds[s]=0
            w[w<0]=s;w[s]=s
            for _ in range(12):
                ds+=ds[w];w=w[w]
                if np.all(w==s):break
            counts=np.bincount(ds[o],minlength=r[kind].shape[1]).cumsum()
            assert np.array_equal(counts[:r[kind].shape[1]],r[kind][j]),kind
        del mat
    for j,s in enumerate(r['origin'][:num]):
        u=int(slab[s]);reachable=set(x for x in v[s] if t[x]!=u)
        n1=n2=1
        for d in range(1,K//2):
            u=(u+1)%K;z=v[slab==u]
            marked=np.isin(z,list(reachable));down=t[z]==u
            assert not (marked&~down).any()
            take=marked.any(1);n1+=int(take.sum());n2+=int((marked|~down).all(1).sum())
            assert n1==r['arrows'][j,d] and n2==r['alllower'][j,d]
            reachable=set(z[take][~down[take]])
        frontier={int(s)};seen=set(frontier)
        for d in range(n):
            if touch[list(frontier)].any():break
            frontier={int(z) for z in g[list(frontier)].ravel() if slab[z]==slab[s]}-seen
            seen.update(frontier);assert frontier
        assert d==r['near'][j]
def small():
    f=m.root/'ordinary3_Opposite32k01/paths/block_00180000/1.npz'
    with np.load(f) as z:
        g=ints(z['p'][:,6:11]);v=ints(z['p'][:,1:6]);t=ints(z['v'][:,1]%40)
    q=calc(g,v,t,40,2,num=96,verify=12)
    print('LowB 32k independent reference passed',m.mem(),flush=True)
def main():
    small()
    for tag in ['primary','repeat']:
        for r in analyze.get(tag):
            name=r['name'];s=r['t'];f=Path(f'obs_{name}_{s}.npz')
            if f.exists():
                with np.load(f) as z:assert z['hash']==r['hash']
                continue
            m.gate();start=time.perf_counter()
            g,info=m.read_h(name,s)
            assert r['hash']==info['hash']
            v,t,O=obsread.layer_data(name,s,info)
            ans=calc(g,v,t,80,10000000+s+int(name[1]),verify=1 if s==400000 else 0)
            assert np.array_equal(ans['O'],r['O']) and np.array_equal(ans['cnt'],r['slabs'])
            with f.open('xb') as out:np.savez_compressed(out,**ans,hash=info['hash'],t=s,name=name)
            print(name,s,'sec',round(time.perf_counter()-start,1),'MiB',m.mem(),flush=True)
            del g,v,t,ans
if __name__=='__main__':
    assert __debug__
    main()
