from score import *
def squares(p,source,bulk):
    sizes=np.array([4,3,6,6])
    ori=np.sign(np.cos(2*np.pi*(np.arange(6)+.15)/6)).astype(int)
    sign=np.where(p[:,0]<2+np.where(p[:,3]==0,source,bulk)*ori[p[:,2]],1,-1)
    def bump(x,y):return np.ravel_multi_index(((p+[x,y,0,0])%sizes).T,sizes)
    sites=np.stack([bump(0,0),bump(1,1),bump(1,0),bump(0,1)],axis=1)
    sites[sign>0]=sites[sign>0][:,[2,3,0,1]]
    return sites,sign
def cycle(R):
    adj=defaultdict(set)
    for i,j in R:adj[i].add(j);adj[j].add(i)
    if len(adj)<3 or any(len(a)!=2 for a in adj.values()):return False
    seen=set();stack=[next(iter(adj))]
    while stack:
        i=stack.pop()
        if i not in seen:
            seen.add(i);stack.extend(adj[i])
    return len(seen)==len(adj)
def incidence(v,sites):
    key={tuple(sorted(edge)):i for i,edge in enumerate(sites[:,:2])}
    key.update({tuple(sorted(edge)):i+len(sites) for i,edge in enumerate(sites[:,2:])})
    assert len(key)==len(sites)*2
    lookup=np.full((432,432),-1,int)
    for (a,b),value in key.items():lookup[a,b]=lookup[b,a]=value
    incid=[[] for i in range(len(key))]
    for a,b in combinations(range(5),2):
        ids=np.flatnonzero((v[:,a]<432)&(v[:,b]<432))
        ix=lookup[v[ids,a],v[ids,b]]
        for j in np.flatnonzero(ix>=0):incid[ix[j]].append(ids[j])
    return incid
def legal(v,site,star):
    a,b,c,d=site
    z=v[star]
    ac=(z==c).any(1);ad=(z==d).any(1)
    if not (ac^ad).all() or ac.sum()!=ad.sum():return False
    pairs=z[~np.isin(z,site)].reshape(len(z),2)
    R=set(map(tuple,pairs[ac]))
    return R==set(map(tuple,pairs[ad])) and cycle(R)
def changed(v,sites,incid,select):
    copy=v.copy()
    for j in select:
        a,b,c,d=sites[j]
        for i in incid[j]:
            assert np.array_equal(v[i],copy[i])
            q=copy[i]
            if c in q:q[q==a]=d
            else:q[q==b]=c
    return np.sort(copy,axis=1)
def audit_copy(v,data):
    h,x,old=data
    ids=np.argsort(x[:,0])
    u=x[ids];v=np.searchsorted(u[:,0],v)
    assert np.all(v<len(x))
    w=np.c_[old[:,0],v,neighbors(v,len(u))]
    q=api.Geometry((h,u,w));q.audit()
    assert q.info()==api.Geometry(data).info() or q.counts()[3:].tolist()==api.Geometry(data).counts()[3:].tolist()
def onepath(i):
    path=base/'pilot'/str(i);meta=json.loads((path/'run.json').read_bytes())
    d,p=start(meta['source'],meta['bulk'])
    sites,sign=squares(p,meta['source'],meta['bulk'])
    free=np.flatnonzero(p[:,3]!=0)
    hh=[]
    for k in range(16):
        guard.gate()
        data,_=load(path/f's{k:02d}.npz')
        v=data[1][data[2][:,1:6],0]
        inc=incidence(v,sites)
        old=np.array([len(x)>0 for x in inc[:432]])
        new=np.array([len(x)>0 for x in inc[432:]])
        assert old[p[:,3]==0].all() and not new[p[:,3]==0].any()
        good=[j for j in free if old[j] and not new[j] and legal(v,sites[j],inc[j])]
        if k==0:
            assert old.all() and not new.any() and len(good)==len(free)
            alt=changed(v,sites,inc,free)
            h=sign.reshape(4,3,6,6)[:,0].copy();h[:,:,1:]*=-1
            _,target=mesh(6,h,(4,3))
            assert set(map(tuple,alt))==set(map(tuple,np.sort(target,axis=1)))
            if i==0:audit_copy(alt,data)
        if k in (0,15) and good:
            a=good[:1];w=changed(v,sites,inc,a)
            rev=sites.copy();rev[a]=rev[a][:,[2,3,0,1]]
            inc2=incidence(w,rev)
            assert legal(w,rev[a[0]],inc2[a[0]])
            assert set(map(tuple,changed(w,rev,inc2,a)))==set(map(tuple,v))
            if k==15:audit_copy(w,data)
        o=old[free];n=new[free]
        hh.append([100*k,int(o.sum()),int(n.sum()),int((~o&~n).sum()),int((o&n).sum()),len(good)])
    print(i,hh[0],hh[1],hh[-1],flush=True)
    put(base/f'diag{i}.json',hh)
if __name__=='__main__':
    job=guard.limit()
    for i in range(6):
        if (base/f'diag{i}.json').exists():continue
        if not (base/'pilot'/str(i)/'s15.json').exists():break
        onepath(i)
