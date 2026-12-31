from scan import *
def layer_data(name,t,row):
    base=m.root/'large_volume_2026-12-08'/'runs'/name
    file=base/'snapshots'/('state_%d.json.gz'%row['sw'])
    ref=next(x for x in map(json.loads,open(base/'op2_log.jsonl')) if x['sweep']==row['sw'])
    assert ref['state_sha256']==row['hash']
    n=row['n'];v=np.empty((n,5),dtype='i4');h=hashlib.sha256()
    with gzip.open(file,'rb') as f:
        def read():
            z=f.read(1024*1024)
            h.update(z)
            return z
        z=read()
        while b'"pent"' not in z:
            more=read();assert more and len(z)<5*1024**2
            z+=more
        a=nums(z[z.index(b'{',z.index(b'"vtime"'))+1:z.index(b'}')],2)
        a=a[a[:,0].argsort()]
        assert len(a)==ref['N0'] and len(a)<65536 and (np.diff(a[:,0])>0).all()
        while b'{' not in z[z.index(b'"pent"'):]:z+=read()
        z=z[z.index(b'{',z.index(b'"pent"'))+1:]
        k=0
        while True:
            j=z.find(b'}')
            stop=j if j>=0 else z.rfind(b']')+1
            p=nums(z[:stop],6)[:,1:]
            ind=np.searchsorted(a[:,0],p)
            assert np.array_equal(a[ind,0],p)
            v[k:k+len(p)]=ind;k+=len(p)
            if j>=0:break
            more=read();assert more
            z=z[stop:]+more
        assert k==n
        while read():pass
    assert h.hexdigest()==row['hash']
    times=a[:,1].astype('i2')
    order=np.zeros(80,'i8')
    np.maximum.at(order,times,np.bincount(v.ravel(),minlength=len(a)))
    assert np.bincount(times).tolist()==ref['nv'] and order.tolist()==ref['O']
    tm=times[v]
    low,high=tm.min(axis=1),tm.max(axis=1)
    lower=np.where(high-low>1,high,low)
    bot=(tm==lower[:,None])
    assert (bot|(tm==((lower+1)%80)[:,None])).all()
    nbot=bot.sum(axis=1)
    assert np.all((nbot>0)&(nbot<5))
    take=nbot==4
    layer=lower[take]
    tt=np.sort(v[take][bot[take]].reshape(-1,4),axis=1)
    mass=np.bincount(layer,minlength=80)
    assert 2*len(tt)==ref['N41'] and (mass>0).all()
    assert np.array_equal(mass,np.bincount((lower[nbot==1]+1)%80,minlength=80))
    return np.flatnonzero(take),tt,layer,mass,order
