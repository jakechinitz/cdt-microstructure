from late import *
def read(s):return json.loads((here0/s).read_bytes())
def pairs(a):
    return {tuple(sorted(e)) for q in a if q[1]==0 for e in (q[2:4],q[4:])}
def run(i):
    guard.gate()
    prev=here0/f'late_{i}_8'
    out=here0/f'age{i}';out.mkdir()
    with np.load(prev/'end.npz') as z:d=tuple(z[k] for k in 'hvp')
    x=api.Geometry(d);x.audit()
    saved=read(prev/'4.json')
    assert x.info()==saved['info']
    rng=np.random.default_rng(999147+i)
    stream=saved['stream']
    original=get(i,1,0)
    z0=keys(original);E=edgeset(original)
    touched=pairs(np.load(prev/'flips.npy'))
    for j in range(1,6):touched|=pairs(np.load(here0/f'pair_{i}_1/flips{j}.npy'))
    for j in [1000,1250,1500]:
        guard.gate()
        logs=[];vol=[]
        zz=keys(d);e=edgeset(d)
        cpu=time.process_time()
        for k in range(250):
            for ns in (62,63,62,63):
                stream,_=step(x,2592,cp(4408),912261+i,stream)
                a=batch(x,ns*8,200,rng.integers(2**61))
                for q,u,v,c,f in a:logs.append([k,int(q>=ns*8),u,v,c,f])
            vol.append(int(x.counts()[5]))
        dt=time.process_time()-cpu
        d=x.pack();x.audit()
        newz=keys(d);n=edgeset(d)
        assert z0[0]==newz[0]
        a=np.array(logs,dtype='i8').reshape(-1,6)
        loc=pairs(a);gone=set().union(*(u-b for u,b in zip(e,n)))
        m=dict(branch=i,end=j,stream=stream,seconds=dt,vol=vol,info=x.info(),
           remaining=[len(s&q)/len(s) for s,q in zip(z0,newz)],
           old_vertex_lost=len(set(original[1][:,0])-set(d[1][:,0])),
           still_gone=sum(len(r-s) for r,s in zip(E,n)),gone250=len(gone),new_loss=len(gone-touched),
           spatial=int((a[:,1]==0).sum()),timelike=int((a[:,1]==1).sum()),sites=len(loc),fresh=len(loc-touched),
           availability=collect(d))
        touched|=loc
        put(out/f'{j}.json',m)
        with (out/f'flips{j}.npy').open('xb') as fp:np.save(fp,a)
        with (out/f'{j}.npz').open('xb') as fp:np.savez(fp,h=d[0],v=d[1],p=d[2])
        print(i,j,np.mean(vol[-100:]),m['still_gone'],m['gone250'],m['new_loss'],m['availability']['direct'],round(1-np.mean(m['remaining'][1:]),4),m['old_vertex_lost'],guard.mem(),flush=True)
    del x
if __name__=='__main__':
    job=guard.limit();use()
    put(here0/'duration_lock.json',{k:sha(here0/k) for k in ['DURATION.md','duration.py','late_0_8/end.npz','late_1_8/end.npz']})
    run(0);run(1)
