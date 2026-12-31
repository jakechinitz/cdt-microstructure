from moves import *
def edgeset(D):
    return [{e for s in slice_ for e in combinations(s,2)} for slice_ in keys(D)]
def diagonals(S,p):
    E=set().union(*S[1:])
    return {e for e in E if sum((p[e[0]]!=p[e[1]]).tolist())==2 and np.all(p[e[0],2:]==p[e[1],2:])}
def run(i,mix,cpv):
    data,coords=fresh((-2,2)[i],551027+13*i)
    n=5184
    x=api.Geometry(data);x.audit()
    mesh=keys(data);S=edgeset(data);di=diagonals(S,coords)
    assert len(di)==360
    out=here0/f'pair_{i}_{mix}'
    out.mkdir()
    stream='';stats=np.zeros(22,np.int64)
    rng=np.random.default_rng(8610221+i);seed=9304002+135*i
    wtime=cpu=0.
    for k in range(6):
        guard.gate()
        events=[];vol=[]
        startcpu=time.process_time();wall=perf_counter()
        if k:
            for sweep in range(100):
                for section in (62,63,62,63):
                    stream,r=step(x,2592,cpv,seed,stream)
                    stats+=r
                    if mix:
                        swaps=batch(x,section,25,rng.integers(2**61))
                        for j,a,b,c,d in swaps:events.append([sweep,int(j>=section),a,b,c,d])
                h=x.counts()
                assert abs(h[5]-n)<650 and h[4]<24500
                vol.append([int(h[5]),int(h[6])])
        wtime+=perf_counter()-wall;cpu+=time.process_time()-startcpu
        x.audit(k==5)
        D=x.pack();now=keys(D);N=edgeset(D)
        assert mesh[0]==now[0]
        gone=[len(a-b) for a,b in zip(S,N)]
        kept=[len(a&b)/len(a) for a,b in zip(mesh,now)]
        vertices=set(D[1][:,0].tolist());dropped=len(set(range(len(coords)))-vertices)
        missing=len(di-set().union(*N[1:]))
        leaf=np.array(events,dtype='i8').reshape(-1,6)
        spatial=leaf[leaf[:,1]==0,2:];changed={tuple(sorted(y[:2])) for y in spatial}|{tuple(sorted(y[2:])) for y in spatial}
        row=dict(k=k,source=(-2,2)[i],mix=mix,vol=vol,old_n0_lost=dropped,kept=kept,gone=gone,diag_gone=missing,
                 cpu=cpu,elapsed=wtime,stats=stats,stream=stream,spatial=len(spatial),temporal=len(events)-len(spatial),
                 touched=len(changed),current=x.info())
        if k in (0,1,5):
            snap=out/f'{k}.npz'
            with snap.open('xb') as fp:np.savez(fp,h=D[0],v=D[1],p=D[2])
            row.update(snapshot=sha(snap))
        put(out/f'{k}.json',row)
        if mix:
            with (out/f'flips{k}.npy').open('xb') as fp:np.save(fp,leaf)
        print(i,mix,100*k,round(np.mean(vol,axis=0)[0],1) if k else n,sum(gone),missing,round(np.mean(kept[1:]),3),len(spatial),len(changed),round(cpu,2),round(wtime,1),flush=True)
    del x
def main():
    job=guard.limit()
    use()
    assert (here0/'verified.json').exists()
    cal=json.loads((here0/'calibration.json').read_bytes())
    assert cal['c']==4408 and list(cp(4408))==cal['cp']
    m={k:sha(here0/k) for k in ['PLAN.md','MOVES.md','calibration.json','engine.json','verified.json','trial.py','moves.py','random_start.py']}
    put(here0/'pretrial.json',m)
    for i,mix in ((0,0),(0,1),(1,1),(1,0)):
        guard.gate()
        run(i,mix,cal['cp'])
    put(here0/'completed.json',m)
if __name__=='__main__':main()
