"""Fixed-coupling measurement starting at the held 80k states."""
from pair16_v2 import *
from read_pair16_v2 import lines
OUT=DEST.parent/'ordinary5_Fresh16kFrozen01'
SOURCE=DEST/'discard'/'block_00080000'
K=1.018461446276255
NOTE=base/'FROZEN_16K_200K.md'
SOURCE_HASH='d31dfe0b8d2bcb5cb7c6b44c436d635125a9a1699e5f64f026229de57f60a383'
def held():
    return any((p/'STOP').exists() for p in [base,DEST,OUT])
def load(p,epoch):
    rec=read(p/'verified.json')
    check(rec['epoch']==epoch and rec['signature']==d.signature(),'checkpoint identity')
    check(len(rec['items'])==len(rec['streams'])==2 and len(set(rec['streams']))==2,'lanes')
    X=[]
    for i,item in enumerate(rec['items']):
        file=p/item['file']
        check(file.name==str(i)+'.npz' and d.sha(file)==item['sha256'],'geometry digest')
        check(len(bytes.fromhex(rec['streams'][i]))==32,'rng bytes')
        g=d.load_start(file);g.audit()
        m=g.info();x=dict(id=i,g=g,m=m,q=d.score(m))
        check(len(m['V'])==40 and d.state(x)==item['state'],'geometry metadata')
        with np.load(file,allow_pickle=False) as srcfile:
            check(all(np.array_equal(z,srcfile[key]) for z,key in zip(g.pack(),['h','v','p'])),'array order')
        X.append(x)
    gen=np.random.default_rng();gen.bit_generator.state=rec['random']
    return X,rec['streams'],gen
def long_report(buf,end,prev):
    z=np.asarray(buf,float)
    check(z.shape==(20000,2,2),'long block')
    batch=(z[:,:,1]/z[:,:,0]).T.reshape(2,10,2000).mean(2).tolist()
    offsets=(z[:,:,0].mean(0)-TARGET).tolist()
    return dict(end=end,k4=K,batch=batch,offsets=offsets,volume_ok=max(map(abs,offsets))<=1,
        inner=[compare(v[:5],v[5:]) for v in batch],
        between=[compare(u,v) for u,v in zip(prev['batch'],batch)] if prev else [])
def validate():
    check(__debug__ and not held(),'stop or unsafe')
    d.safety();check_slots()
    check(shutil.disk_usage(DEST).free>8*1024**3,'disk space')
    design=read(DEST/'design.json');h=read(DEST/'HELD.json')
    check(d.sha(SOURCE/'verified.json')==SOURCE_HASH and h['end']==80000 and h['k4']==K and not h['ready'],'held state')
    check(design['signature']==d.signature() and design['lams']==[0.,0.] and design['seeds']==SEEDS,'configuration')
    check(design['measured']==PROD==200000 and design['attempts_per_sweep']==STEPS==28160,'sweep convention')
    check(all(d.sha(base/f)==v for f,v in design['files'].items()),'source changed')
    check(cp(K)==(3.4215623928143537,0.5849849021308499,K,.001,16000.),'fixed action')
    last=list(lines(DEST/'gates.jsonl'))[-1]
    check(last['action']=='hold' and all(last[key]==v for key,v in h.items()),'held record')
    X,streams,gen=load(SOURCE,80000)
    with (DEST/'discard'/'profiles.jsonl').open('rb') as f:
        f.seek(-20000,2)
        r=json.loads(f.readlines()[-1])
    check(r['sweeps']==80000 and r['slots']==[d.state(x) for x in X] and r['k4']==K,'saved endpoint')
    return X,streams,gen,design
def step_pair(pool,X,streams):
    futures=[pool.submit(run4,x,K,SEEDS[i],streams[i]) for i,x in enumerate(X)]
    results=[f.result() for f in futures]
    streams[:]=[r[0] for r in results]
    return [list(t) for t in zip(*[r[1] for r in results])],[r[2] for r in results]
def start():
    X,streams,gen,design=validate()
    OUT.mkdir()
    freeze=dict(cp=cp(K),source=str(SOURCE),source_hash=SOURCE_HASH,discard=80000,
        old_gate_met=False,authorization='Jake requested fixed continuation at the held value',protocol=d.sha(NOTE))
    d.write(OUT/'common_frozen.json',freeze)
    d.write(OUT/'design.json',dict(cp=cp(K),seeds=SEEDS,measured=PROD,attempts_per_sweep=STEPS,
        starts=design['starts'],lams=[0.,0.],signature=d.signature(),source_design=d.sha(DEST/'design.json'),
        freeze=d.sha(OUT/'common_frozen.json'),code=d.sha(Path(__file__)),source_files=design['files']))
    p=OUT/'measurement';p.mkdir()
    c=d.checkpoint(p,0,X,streams,gen)
    a=read(SOURCE/'verified.json');b=read(c/'verified.json')
    check(all(a[key]==b[key] for key in ['items','random','streams','signature']),'handoff mismatch')
    log('80k handoff exact, k4 locked',K,'target',PROD,'per web')
    buf=[];lb=[];prev=None;previous=None;tick=time.monotonic()
    with ThreadPoolExecutor(2) as pool,(OUT/'gates.jsonl').open('x') as gates,(OUT/'long.jsonl').open('x') as longer,(p/'profiles.jsonl').open('x') as out:
        for end in range(4,PROD+1,4):
            series,stats=step_pair(pool,X,streams)
            buf.extend(series);lb.extend(series)
            save(out,dict(sweeps=end,k4=K,counts=series,slots=[d.state(x) for x in X],stats=stats))
            if end%100==0:
                stop=held()
                if end%1000==0 or stop:d.checkpoint(p,end,X,streams,gen)
                if end==100 or end%500==0:log('measured',end,'seconds',round(time.monotonic()-tick,2))
                if end%5000==0:
                    prev=report(buf,K,end,prev);buf=[]
                    save(gates,dict(phase='measurement',action='monitor',next_k4=K,**prev))
                    log('offsets',prev['offsets'],'within',prev['here'])
                if end%20000==0:
                    previous=long_report(lb,end,previous);lb=[]
                    save(longer,previous);log('long offsets',previous['offsets'])
                if stop:log('stop at checkpoint',end);return
    d.write(OUT/'complete.json',dict(cp=cp(K),end=PROD,cumulative=280000,gates=d.sha(OUT/'gates.jsonl'),long=d.sha(OUT/'long.jsonl')))
    log('complete')
if __name__=='__main__':
    if sys.argv[1:]==['--start']:
        worker=psutil.Process()
        worker.nice(psutil.IDLE_PRIORITY_CLASS)
        check(worker.nice()==psutil.IDLE_PRIORITY_CLASS,'priority')
        with (base/'pair_v2.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            start()
    else:
        X,rng,gen,design=validate()
        print('verified',K,[(x['m']['N41'],x['m']['N32']) for x in X])
