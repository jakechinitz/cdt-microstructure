"""One-shot queued continuation of the two fresh 16k lineages. No shape feedback."""
import continue16_frozen as old
from continue16_frozen import base,read,log,d,check,SEEDS,OUT,K,save,np,compare,lines
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,time,sys,json,psutil,msvcrt,shutil
RUN=OUT.parent/'ordinary5_Grown32k01'
ARM=base/'grow32_armed.json'
ARCHIVE=base.parent.parent/'Registered32k'
END=OUT/'measurement'/'block_00200000'
PID=31656
PLAN=[('ramp',16000),('settle',20000),('measurement',200000)]
FIXED=(3.4215623928143537,.5849849021308499,1.018461446276255,.001)
def target(label,n):
    if label=='ramp':return 16000+2*((n+1)//2)
    return 32000
def attempts(t):return (44*t+12)//25
def reject_stop():
    check(not (base/'HOLD_GROW32').exists() and not (RUN/'STOP').exists() and not old.held(),'manual hold')
def locks():
    files=[Path(__file__),base/'GROW_FRESH_32.md',base/'room32.json',base/'room32.py',base/'pair16_v2.py',base/'continue16_frozen.py',base/'read_pair16_v2.py',base/'clearance.py',base/'calibrate16.py',OUT/'design.json',OUT/'common_frozen.json']
    return {str(p):d.sha(p) for p in files}
def capacity():
    total=0
    for p in psutil.process_iter(['name','pid']):
        name=(p.info['name'] or '').lower()
        if name in ('cdt4z.exe','cdt4.exe'):total+=1
        if p.pid==os.getpid() or not name.startswith('python'):continue
        try:args={Path(x).name.lower() for x in p.cmdline()}
        except (psutil.AccessDenied,psutil.NoSuchProcess):continue
        if args & {'ordinary200k.py','continue16_frozen.py','pair16_v2.py','calibrate16.py','grow_fresh32.py'}:total+=2
        elif args & {'driver.py','paired_50k.py'}:total+=4
    return total
def preflight():
    reject_stop();d.safety()
    check(__debug__ and not RUN.exists() and shutil.disk_usage(OUT).free>10*1024**3,'destination or disk')
    check((ARCHIVE/'HOLD').exists() and not (OUT.parent/'r5_registered32k_2026-12-29'/'launch.json').exists(),'archived queue')
    q=read(OUT/'design.json')
    check(q['signature']==d.signature() and q['code']==d.sha(Path(old.__file__)) and q['freeze']==d.sha(OUT/'common_frozen.json'),'build mismatch')
    check(q['cp']==read(OUT/'common_frozen.json')['cp']==list(FIXED)+( [16000.] ) and K==FIXED[2],'source physics')
    check(q['attempts_per_sweep']==attempts(16000)==28160 and q['lams']==[0.,0.] and q['seeds']==SEEDS and [x['seed'] for x in q['starts']]==[16171,16399],'wrong source')
    for entry in q['starts']:check(d.sha(base/entry['file'])==entry['sha256'],'lineage')
    return q
def endpoint():
    check((OUT/'complete.json').exists(),'missing completion record')
    r=read(OUT/'complete.json')
    check(r['end']==200000 and r['cumulative']==280000 and r['cp']==list(FIXED)+[16000.],'unfinished 16k measurement')
    check(r['gates']==d.sha(OUT/'gates.jsonl') and r['long']==d.sha(OUT/'long.jsonl'),'monitor file')
    check(len(list(lines(OUT/'gates.jsonl')))==40 and len(list(lines(OUT/'long.jsonl')))==10,'incomplete source')
    with (OUT/'measurement'/'profiles.jsonl').open('rb') as f:
        f.seek(-24000,2);last=json.loads(f.readlines()[-1])
    rec=read(END/'verified.json')
    check(last['sweeps']==200000 and last['k4']==K and last['slots']==[m['state'] for m in rec['items']],'endpoint profile')
    return old.load(END,200000)
def do4(x,seed,rng,label,at):
    counts=[];stats=np.zeros((7,3),dtype=np.int64)
    for n in range(at-3,at+1):
        t=target(label,n)
        rng,v=x['g'].step((*FIXED,float(t)),attempts(t),seed,rng)
        stats+=v
        h=x['g'].counts()
        check(h[0]==40 and h[4]==h[5]+h[6] and abs(h[5]-t)<.04*t,'geometry or volume safety')
        counts.append([int(h[5]),int(h[6])])
    x['m']=x['g'].info();x['q']=d.score(x['m'])
    return rng,counts,stats.tolist()
def monitoring(z,n,prev):
    v=np.asarray(z,float);length=len(v)
    check(v.shape==(length,2,2) and length in (5000,20000),'block')
    b=(v[:,:,1]/v[:,:,0]).T.reshape(2,10,length//10).mean(2).tolist()
    off=(v[:,:,0].mean(0)-32000).tolist()
    return dict(end=n,k4=K,offsets=off,batch=b,volume_ok=max(map(abs,off))<=1,
       inner=[compare(x[:5],x[5:]) for x in b],between=[compare(x,y) for x,y in zip(prev['batch'],b)] if prev else [])
def launch():
    q=preflight()
    check(read(ARM)['locks']==locks(),'locked protocol changed')
    X,streams,gen=endpoint()
    check(capacity()<=2,'occupied slots');reject_stop()
    RUN.mkdir()
    d.write(RUN/'design.json',dict(source=str(END),source_digest=d.sha(END/'verified.json'),source_completion=d.sha(OUT/'complete.json'),
        starts=q['starts'],seeds=SEEDS,signature=d.signature(),arm=d.sha(ARM),fixed=FIXED,schedule=PLAN,period=40,lams=[0,0],target_N41=32000,attempts_per_fixed_sweep=attempts(32000)))
    parent=END
    with ThreadPoolExecutor(max_workers=2) as pool:
        for label,limit in PLAN:
            dest=RUN/label;dest.mkdir()
            p=d.checkpoint(dest,0,X,streams,gen)
            a,b=read(parent/'verified.json'),read(p/'verified.json')
            check(all(a[k]==b[k] for k in ('items','streams','random','signature')),'phase continuity')
            log('verified checkpoint handoff',label,limit,'couplings',FIXED)
            start=time.monotonic()
            with (dest/'profiles.jsonl').open('x') as out,(dest/'gates.jsonl').open('x') as gates,(dest/'long.jsonl').open('x') as longer:
                batches=[[],[]];prev=[None,None]
                for end in range(4,limit+1,4):
                    jobs=[pool.submit(do4,x,SEEDS[i],streams[i],label,end) for i,x in enumerate(X)]
                    res=[v.result() for v in jobs];streams=[v[0] for v in res]
                    series=[list(t) for t in zip(*[v[1] for v in res])]
                    targets=[target(label,j) for j in range(end-3,end+1)]
                    save(out,dict(sweeps=end,k4=K,targets=targets,counts=series,slots=[d.state(x) for x in X],stats=[v[2] for v in res]))
                    if label!='ramp':
                        for i,(w,f) in enumerate(((5000,gates),(20000,longer))):
                            batches[i].extend(series)
                            if end%w==0:
                                prev[i]=monitoring(batches[i],end,prev[i]);save(f,prev[i]);batches[i]=[]
                                if i:log(label,end,'offsets',prev[i]['offsets'])
                    if end%100==0:
                        stop=(base/'HOLD_GROW32').exists() or (RUN/'STOP').exists()
                        if end%1000==0 or stop:
                            parent=d.checkpoint(dest,end,X,streams,gen)
                        if end%500==0 or end==100:log(label,end,targets[-1],[x['m']['N41'] for x in X],round(time.monotonic()-start,2))
                        if stop:log('stopped at checkpoint',end);return
            d.write(dest/'complete.json',dict(end=limit,endpoint=d.sha(parent/'verified.json'),gates=d.sha(dest/'gates.jsonl'),long=d.sha(dest/'long.jsonl')))
    d.write(RUN/'complete.json',dict(end=200000,source=d.sha(END/'verified.json'),last=d.sha(parent/'verified.json'),fixed=FIXED))
    log('32k pair complete')
def wait():
    preflight()
    worker=psutil.Process(PID)
    check('continue16_frozen.py' in [Path(t).name for t in worker.cmdline()],'wrong worker')
    d.write(ARM,dict(locks=locks(),pid=os.getpid(),worker=PID,created=worker.create_time(),schedule=PLAN,fixed=FIXED,source=str(END)))
    log('ARMED for both fresh 16k endpoints',PID,'after exit')
    i=0
    while worker.is_running():
        reject_stop()
        if i%30==0:log('waiting for 16k',max(p.name for p in (OUT/'measurement').glob('block_*') if (p/'verified.json').exists()))
        i+=1;time.sleep(10)
    check((OUT/'complete.json').exists(),'16k exit before completion')
    while capacity()>2:
        reject_stop();log('waiting for free slots');time.sleep(30)
    launch()
if __name__=='__main__':
    if sys.argv[1:]==['--arm']:
        with (base/'grow32.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
            wait()
    else:print('No action without --arm')
