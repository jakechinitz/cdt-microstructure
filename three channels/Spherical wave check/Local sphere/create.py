from plant import *
def construct(i,k):
    guard.gate()
    d,src=archived(i,k)
    s=60421+i+(k-110000)//1000
    z=prepare(d,s)
    build(d,z,np.ones(len(z['disk']),bool),True)
    a=work/f'copy_{i}_{k}'
    a.mkdir(exist_ok=True)
    cases=list(sources(z,s+15430))
    keys=[(w,m,sg) for w,m,r in cases for sg in [1,-1]]
    perms=np.random.default_rng(s+812).permutation(len(keys))
    orders=[q for w,m,r in cases for q in [r,~r]]
    def save(name,**items):
        f=a/name
        if f.exists():
            with np.load(f) as h:assert all(np.array_equal(h[k],v) for k,v in items.items())
        else:
            with f.open('xb') as u:np.savez(u,**items)
        return sha(f)
    manifest=dict(s=s,sha=src,plan=sha(work/'PLAN.md'),parent=pids[i],epoch=k,n=len(z['disk']),raw=z['raw'],
                layers=z['layers'],counts=np.array([(z['t'][z['disk'][:,0]]==k).sum() for k in z['layers']]),
                orders=orders,labels=[keys[j] for j in perms],disks=z['disk'])
    files={}
    files['markers.npz']=save('markers.npz',**{k:z[k] for k in ('x','mask','layers','peak','t')})
    files['ref.npz']=save('ref.npz',v=d[2][:,1:6].astype('i4'))
    stream=work/f'status_{i}_{k}.txt'
    print(i,k,manifest['n'],manifest['counts'],flush=True)
    for b,j in enumerate(perms):
        guard.gate()
        name=f'v{b:02}.npz'
        if (a/name).exists():
            with np.load(a/name) as zz:assert zz['v'].shape==d[2][:,1:6].shape
            files[name]=sha(a/name)
        else:
            v=build(d,z,orders[j])
            files[name]=save(name,v=v.astype('i4'))
            del v
        with stream.open('a') as f:print(name,files[name],guard.mem(),file=f)
    put(a/'inputs.json',files)
    put(a/'key.json',manifest)
    print('built',i,k,guard.mem(),flush=True)
if __name__=='__main__':
    job=guard.limit()
    for k in times:
        for i in (0,1):construct(i,k)
