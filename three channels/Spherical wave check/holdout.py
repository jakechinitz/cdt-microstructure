from fixed import *
gain=0.0819719293389378
def dummy(v,nt,n):
    keys=sortedkeys(v,tr,n)
    _,ids,cnt=np.unique(keys.ravel(),return_inverse=True,return_counts=True)
    labels,al,vo,ar=map(np.stack,zip(*(simplex(k) for k in range(1,5))))
    return ar[nt-1]/cnt[ids].reshape(len(v),10),vo[nt-1]
def metric(h,B):
    d=h-np.roll(h,-1,0)-np.roll(h,-1,1)+np.roll(np.roll(h,-1,0),-1,1)
    a=d*gain;ref=la.norm(a)
    return dict(corr=np.corrcoef(a.ravel(),B[0].ravel())[0,1],relative=la.norm(B[0]-a)/ref,
                rms=np.sqrt(np.sum(B**2,axis=(1,2)))/ref,projections=np.einsum('ij,kij->k',a,B)/ref**2)
def main():
    rng=np.random.default_rng(56177)
    L=10;c=(20,3)
    level=rng.integers(-2,3,(L,L))
    rank=rng.random((20,L,L)).argsort(axis=0)
    g=np.where(rank<10+level,1,-1)
    data={}
    for name in ('plus','minus','renumber','dummy'):
        guard.gate()
        p,v=mesh(L,-g if name=='minus' else g,c)
        if name=='renumber':
            ids=rng.permutation(len(p))
            p[ids]=p.copy()
            v=ids[v]
            rng.shuffle(v)
            v=np.take_along_axis(v,rng.random(v.shape).argsort(axis=1),axis=1)
        h,B,vol=read(p,v,L,c,weight_rule=dummy if name=='dummy' else weight)
        if name=='renumber':
            assert np.max(abs(data['plus']['B']-B))<1e-10 and np.allclose(data['plus']['H'],h)
        data[name]=dict(B=B,H=h,stats=metric(h,B))
        print(name,data[name]['stats'],flush=True)
    B=(data['plus']['B']-data['minus']['B'])/2
    h=data['plus']['H']
    assert np.allclose(h,-data['minus']['H'])
    data['paired']=dict(H=h,B=B,stats=metric(h,B))
    print('paired',data['paired']['stats'])
    put(here/'holdout.json',data)
if __name__=='__main__':
    job=guard.limit()
    main()
