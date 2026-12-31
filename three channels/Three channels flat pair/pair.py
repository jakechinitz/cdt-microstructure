"""Two ordinary, unassisted r=3 histories. No older geometry is loaded."""
import os,sys,datetime as dt,time,shutil,msvcrt,subprocess,secrets,json,math,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.dont_write_bytecode=True
base=Path(__file__).resolve().parent
root=base.parents[2]
engine=root/'02 Research/Boundary growth 2026-12-25/R5 200k/Exchange'
src=engine/'Fresh16k'
p=Path('C:/cdt_phase_test')
run=p/'ordinary3_Fresh16k01'
sys.path[:0]=[str(engine),str(src),str(p/'match'),str(base.parent/'Five channels')]
import driver as d, numpy as np,psutil
from mesh16 import make
sha=d.sha
LOCK=base/'PRELAUNCH.json'
FIX=(2.20205311516,.326138328034)
steps=28160
def cp(k):return (*FIX,float(k),.001,16000.)
def read(path):return json.loads(path.read_bytes())
def log(*a):print(dt.datetime.now().astimezone().isoformat(timespec='seconds'),*a,flush=True)
def check(ok,why):
    if not ok:raise RuntimeError(why)
def files():
    root71=p/'anchor_128k_2026-12-17/tools'
    paths=[Path(__file__),base/'RULE_R3_FLAT.md',base/'score.py',src/'mesh16.py',src/'read_pair16_v2.py',
            engine/'validation.json',p/'cdt4z.exe',p/'match/match_analysis.py',p/'match/verdict.py',
            base.parent/'Five channels/score_grown32.py',*sorted(root71.glob('read_71*.py'))]
    return {str(k):sha(k) for k in paths}
def prepare():
    check(__debug__ and not LOCK.exists() and not run.exists(),'already allocated')
    d.safety()
    check(sha(p/'cdt4z.exe')==read(engine.parent/'manifest.json')['engine_hash'],'audit executable')
    if not (base/'seeds.json').exists():
        d.write(base/'seeds.json',dict(mesh=[310000+secrets.randbelow(10000),330000+secrets.randbelow(10000)],
                                      streams=[1+secrets.randbelow(2**60) for _ in range(2)]))
    seeds=read(base/'seeds.json');mm=[]
    check(len(set(seeds['streams']))==2,'streams')
    for i,box in enumerate(((1,1,1,2),(1,1,2,2))):
        seed=seeds['mesh'][i]
        path=base/f'start{seed}.json'
        start,stats=make(seed,box)
        if not path.exists():d.write(path,start)
        check(read(path)==json.loads(json.dumps(start)),'construction')
        a=json.loads(subprocess.check_output([str(p/'cdt4z.exe'),'audit',str(path),'--links'],creationflags=subprocess.CREATE_NO_WINDOW))
        check(a['verify_ok'] and a['links_checked'] and a['link_failures']==a['foliation_slice_defects']==a['euler_char']==0,'audit')
        check(a['N41']==16000 and a['N32']==12160 and a['volume_profile']==[400]*40,'initial volume')
        g=d.load_start(path);g.audit()
        check(g.info()['V']==a['volume_profile'] and max(g.info()['O'])==a['max_vertex_order'],'features')
        if not (base/f'audit{seed}.json').exists():d.write(base/f'audit{seed}.json',a)
        mm.append(dict(file=path.name,seed=seed,box=box,vertices=a['N0'],n41=a['N41'],n32=a['N32'],sha256=sha(path)))
    check(mm[0]['vertices']!=mm[1]['vertices'],'distinct starts')
    conf=dict(locked=dt.datetime.now().astimezone().isoformat(),starts=mm,streams=seeds['streams'],cp_initial=cp(.925),
              period=40,attempts_per_sweep=steps,settle=80000,measure=200000,score_last=100000,
              lams=[0.,0.],exchange=False,signature=d.signature(),hashes=files())
    d.write(LOCK,conf)
    with (base/'PRELAUNCH.sha256').open('x') as f:f.write(sha(LOCK)+'  PRELAUNCH.json\n')
    log('Prelaunch',sha(LOCK),mm)
def verify():
    conf=read(LOCK)
    check(__debug__ and (base/'PRELAUNCH.sha256').read_text().split()[0]==sha(LOCK),'registration')
    check(conf['hashes']==files() and conf['signature']==d.signature(),'code or rules changed')
    for a in conf['starts']:check(sha(base/a['file'])==a['sha256'],'starting geometry')
    return conf
def four(x,k,seed,state):
    g=x['g']; series=[];tot=np.zeros((7,3),np.int64)
    for j in range(4):
        state,stats=g.step(cp(k),steps,seed,state)
        h=g.counts()
        check(h[0]==40 and h[5]+h[6]==h[4] and abs(h[5]-16000)<640,'volume or counts')
        series.append([int(h[5]),int(h[6])]);tot+=stats
    x['m']=g.info()
    x['q']=d.score(x['m'])
    return state,series,tot.tolist()
def write(f,r):
    f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    f.flush()
def start():
    check(not run.exists(),'run directory exists')
    d.safety();conf=verify()
    check(shutil.disk_usage(p).free>8*2**30,'disk')
    workers=[]
    for proc in psutil.process_iter(['name','pid']):
        if proc.pid==os.getpid() or not (proc.info['name'] or '').lower().startswith('python'):continue
        try:args=[Path(t).name.lower() for t in proc.cmdline()]
        except (psutil.AccessDenied,psutil.NoSuchProcess):continue
        if set(args)&{'pair.py','driver.py','ordinary200k.py','paired_50k.py','pair16_v2.py','continue16_frozen.py','grow_fresh32.py'}: workers.append(proc.pid)
    check(not workers,'another sampler running')
    check(not (base/'STOP').exists(),'stop requested')
    X=[]
    for i,a in enumerate(conf['starts']):
        g=d.load_start(base/a['file']);g.audit();m=g.info()
        check(m['V']==[400]*40 and m['N4']==steps,'initial state')
        X.append(dict(id=i,g=g,m=m,q=d.score(m)))
    run.mkdir()
    d.write(run/'design.json',conf)
    d.write(run/'launch.json',dict(pid=os.getpid(),when=dt.datetime.now().astimezone().isoformat(),lock=sha(LOCK)))
    rng=np.random.default_rng(311640);streams=['','']
    tic=time.monotonic();k=.925;applied=[]
    log('Ordinary pair started',run,os.getpid(),cp(k))
    with ThreadPoolExecutor(2) as pool,(run/'volume.jsonl').open('x') as offsets:
        for label,limit in [('settle',80000),('measurement',200000)]:
            folder=run/label;folder.mkdir()
            d.checkpoint(folder,0,X,streams,rng)
            startphase=time.monotonic();buf=[]
            with (folder/'profiles.jsonl').open('x') as f:
                for end in range(4,limit+1,4):
                    jobs=[pool.submit(four,x,k,conf['streams'][i],streams[i]) for i,x in enumerate(X)]
                    results=[j.result() for j in jobs]
                    streams=[r[0] for r in results]
                    check(streams[0]!=streams[1],'stream collision')
                    counts=[list(t) for t in zip(*[r[1] for r in results])]
                    buf.extend(counts)
                    write(f,dict(sweeps=end,k4=k,counts=counts,slots=[d.state(x) for x in X],stats=[r[2] for r in results]))
                    if end%100:continue
                    stop=(run/'STOP').exists() or (base/'STOP').exists()
                    if end%1000==0 or stop:
                        d.checkpoint(folder,end,X,streams,rng)
                    if stop:
                        log('User hold',label,end);return
                    if end==100 or end%500==0:log(label,end,'seconds',round(time.monotonic()-startphase,2),'k4',k,'N41',[x['m']['N41'] for x in X])
                    if end%1000:continue
                    shift=np.mean(np.asarray(buf)[:,:,0],axis=0)-16000;buf=[]
                    old=k
                    if label=='settle' and end<=60000:
                        if end>40000:applied.append(k)
                        if end<60000:k=float(k+np.clip(.0005*shift.mean(),-.003,.003))
                        else:
                            check(len(applied)==20,'freeze window')
                            k=math.fsum(applied)/20
                            d.write(run/'frozen.json',dict(cp=cp(k),applied=applied,after=end))
                            log('Frozen for last 20k settling and measurement',cp(k))
                    write(offsets,dict(phase=label,end=end,offsets=shift.tolist(),used=old,next_k4=k))
            endpoint=folder/('block_%08d'%limit)/'verified.json'
            d.write(folder/'complete.json',dict(end=limit,profiles=sha(folder/'profiles.jsonl'),endhash=sha(endpoint),cp=cp(k)))
            check(read(run/'frozen.json')['cp']==list(cp(k)) and verify()==conf,'freeze integrity')
            log('Finished',label,limit)
    d.write(run/'complete.json',dict(end=200000,discard=80000,cp=cp(k),volume=sha(run/'volume.jsonl'),seconds=time.monotonic()-tic))
    log('Both finished. Scoring frozen window.')
    import score
    score.main()
    log('Scores saved.')
if __name__=='__main__':
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    if sys.argv[1:]==['--prepare']:prepare()
    elif sys.argv[1:]==['--start']:
        with (base/'pair.lck').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            start()
    else:print('Choose --prepare or --start')
