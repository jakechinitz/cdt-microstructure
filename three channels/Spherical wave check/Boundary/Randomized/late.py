from trial import *
def get(i,j=1,k=5):
    root=here0/f'pair_{i}_{j}'
    p=root/f'{k}.npz';assert sha(p)==json.loads(p.with_suffix('.json').read_bytes())['snapshot']
    with np.load(p) as z:return tuple(z[key] for key in 'hvp')
def late(i,rate):
    guard.gate()
    D=get(i);G=api.Geometry(D);G.audit()
    zz=keys(D);S=edgeset(D);first=get(i,1,0)
    z0=keys(first);E0=edgeset(first)
    touched=set()
    for k in range(1,6):
        a=np.load(here0/f'pair_{i}_1/flips{k}.npy')
        for r in a[a[:,1]==0,2:]:
            touched.update([tuple(sorted(r[:2])),tuple(sorted(r[2:]))])
    seed=912261+i
    rng=np.random.default_rng(663553+i);stream=''
    tm=uu=0.;logs=[];vol=[]
    cpv=cp(4408)
    out=here0/f'late_{i}_{rate}'
    out.mkdir()
    for j in range(5):
        guard.gate()
        startcpu=time.process_time();wall=perf_counter()
        for k in range(50):
            for ns in (62,63,62,63):
                stream,_=step(G,2592,cpv,seed,stream)
                if rate:
                    a=batch(G,ns*rate,25*rate,rng.integers(2**61))
                    for q,u,v,c,d in a:logs.append([50*j+k,int(q>=ns*rate),u,v,c,d])
            vol.append(int(G.counts()[5]))
        uu+=time.process_time()-startcpu;tm+=perf_counter()-wall
        G.audit(j==4)
        state=G.pack();e=edgeset(state);z=keys(state)
        assert z[0]==z0[0]
        a=np.array(logs,dtype='i8').reshape(-1,6)
        loc=set()
        for r in a[a[:,1]==0,2:]:
            loc.update([tuple(sorted(r[:2])),tuple(sorted(r[2:]))])
        gone=set().union(*(s-n for s,n in zip(S,e)))
        m=dict(j=50*(j+1),rate=rate,branch=i,cpu=uu,elapsed=tm,vol=vol,info=G.info(),spatial=int((a[:,1]==0).sum()),temporal=int(a[:,1].sum()),touched=len(loc),newly_touched=len(loc-touched),new_loss=len(gone-touched),gone=len(gone),grid_gone=sum(len(s-n) for s,n in zip(E0,e)),remaining=[len(s&n)/len(s) for s,n in zip(zz,z)],original=[len(s&n)/len(s) for s,n in zip(z0,z)],old_vertex_lost=len(set(first[1][:,0])-set(state[1][:,0])),stream=stream)
        put(out/f'{j}.json',m)
    with (out/'flips.npy').open('xb') as fp:np.save(fp,a)
    with (out/'end.npz').open('xb') as fp:np.savez(fp,h=state[0],v=state[1],p=state[2])
    print(i,rate,m['gone'],m['grid_gone'],m['spatial'],m['new_loss'],round(uu,2),round(np.mean(vol[-100:]),1),guard.mem(),flush=True)
    del G
if __name__=='__main__':
    job=guard.limit()
    use()
    manifest=json.loads((here0/'completed.json').read_bytes())
    assert all(sha(here0/k)==v for k,v in manifest.items())
    put(here0/'beforelate.json',{k:sha(here0/k) for k in ['LATE.md','late.py','completed.json']})
    for i,rate in ((0,0),(0,1),(0,8),(1,8),(1,1),(1,0)):late(i,rate)
