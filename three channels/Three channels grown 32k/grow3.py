"""Continuation of both completed r3 flat webs with their original streams."""
import sys,os,datetime as dt,shutil,msvcrt,time,math,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'Three channels flat pair'))
import pair as parent
from pair import check,log,d,p,read,write,np,psutil,sha
run=p/'ordinary3_Grown32k01'
src=parent.run/'measurement/block_00200000'
result16=parent.run/'score_20261230_012359_123399/results.json'
LOCK=base/'PRELAUNCH.json'
phases=[('ramp',16000),('settle',300000),('measurement',200000)]
def target(label,n):return 16000+2*((n+1)//2) if label=='ramp' else 32000
def attempts(t):return (44*t+12)//25
def cp(k,t=32000):return (*parent.FIX,float(k),.001,float(t))
def design():
    c=parent.verify()
    check(sha(parent.LOCK)=='e044f97e401b27bef1a46cad9261c65a678e15c599689e76f9266cc6d2806970','parent lock')
    last=read(parent.run/'complete.json')
    meta=read(src.parent/'complete.json')
    e=read(src/'verified.json')
    check(sha(src/'verified.json')==meta['endhash']=='3f6b3a606562882c9874344f6b8ef4d0c64782cede10660c3d0fd828c4b612b8','parent checkpoint')
    check(meta['end']==last['end']==e['epoch']==200000 and last['cp']==meta['cp']==list(cp(.9271447250000004,16000)),'parent settings')
    check(e['signature']==c['signature'] and len(e['items'])==2 and len(set(e['streams']))==2 and all(len(t)==64 for t in e['streams']),'parent streams')
    paths=[base/f for f in ('grow3.py','grade3.py','RULE_R3_GROWN32.md')]+[parent.LOCK,src/'verified.json',result16,src.parent/'complete.json',parent.run/'complete.json']
    for i,item in enumerate(e['items']):
        check(item['file']==f'{i}.npz' and item['state']['id']==i and sha(src/item['file'])==item['sha256'],'parent integrity')
    return dict(hashes={str(f):sha(f) for f in paths},parent=str(src),origins=c['starts'],streams=c['streams'],
                signature=c['signature'],period=40,cp_parent=last['cp'],target=32000,phases=dict(phases),score_last=100000,
                exchange=False,lams=[0.,0.],proposals_at_32k=attempts(32000))
def load_pair():
    e=read(src/'verified.json'); X=[]
    for i,item in enumerate(e['items']):
        f=src/item['file'];g=d.load_start(f);g.audit();m=g.info()
        x=dict(id=i,g=g,m=m,q=d.score(m))
        check(d.state(x)==item['state'] and g.counts()[0]==40,'parent state')
        with np.load(f,allow_pickle=False) as a:
            check(all(np.array_equal(a[k],v) for k,v in zip('hvp',g.pack())),'parent reload')
        X.append(x)
    gen=np.random.default_rng(0);gen.bit_generator.state=e['random']
    return X,e['streams'],gen
def prepare():
    check(__debug__ and not LOCK.exists() and not run.exists(),'allocated')
    d.safety();conf=design()
    import grade3
    X,streams,rng=load_pair()
    check(attempts(16000)==parent.steps and attempts(32000)==56320 and target('ramp',16000)==32000,'schedule')
    check(sha(src.parent/'profiles.jsonl')==read(src.parent/'complete.json')['profiles'],'parent profile')
    d.write(LOCK,dict(locked=dt.datetime.now().astimezone().isoformat(),**conf))
    with (base/'PRELAUNCH.sha256').open('x') as f:f.write(sha(LOCK)+'  PRELAUNCH.json\n')
    log('Locked',sha(LOCK),[x['m']['N41'] for x in X])
def verify():
    conf=read(LOCK)
    check(__debug__ and (base/'PRELAUNCH.sha256').read_text().split()[0]==sha(LOCK),'lock')
    check(dict(locked=conf['locked'],**design())==conf,'changed design')
    return conf
def four(x,k,seed,state,label,end):
    g=x['g'];series=[];tot=np.zeros((7,3),np.int64)
    for n in range(end-3,end+1):
        t=target(label,n)
        state,stats=g.step(cp(k,t),attempts(t),seed,state)
        h=g.counts()
        check(h[0]==40 and h[5]+h[6]==h[4] and abs(h[5]-t)<.04*t,'volume or counts')
        series.append([int(h[5]),int(h[6])]);tot+=stats
    x['m']=g.info();x['q']=d.score(x['m'])
    return state,series,tot.tolist()
def start():
    check(not run.exists(),'run directory exists')
    d.safety();conf=verify()
    check(shutil.disk_usage(p).free>8*2**30,'disk')
    workers=[]
    for proc in psutil.process_iter(['name','pid']):
        if proc.pid==os.getpid() or not (proc.info['name'] or '').lower().startswith('python'):continue
        try:args=[Path(t).name.lower() for t in proc.cmdline()]
        except (psutil.AccessDenied,psutil.NoSuchProcess):continue
        if set(args)&{'grow3.py','pair.py','driver.py','ordinary200k.py','paired_50k.py','pair16_v2.py','continue16_frozen.py','grow_fresh32.py'}: workers.append(proc.pid)
    check(not workers,'another sampler running')
    check(not (base/'STOP').exists(),'stop requested')
    X,streams,rng=load_pair()
    prev=read(src/'verified.json')
    run.mkdir()
    d.write(run/'design.json',conf)
    d.write(run/'launch.json',dict(pid=os.getpid(),when=dt.datetime.now().astimezone().isoformat(),lock=sha(LOCK)))
    tic=time.monotonic();k=conf['cp_parent'][2];applied=[]
    log('Ordinary pair started',run,os.getpid(),cp(k,16000))
    with ThreadPoolExecutor(2) as pool,(run/'volume.jsonl').open('x') as offsets:
        for label,limit in phases:
            folder=run/label;folder.mkdir()
            opening=read(d.checkpoint(folder,0,X,streams,rng)/'verified.json')
            check(all(opening[t]==prev[t] for t in ('items','streams','random','signature')),'phase continuity')
            startphase=time.monotonic();buf=[]
            with (folder/'profiles.jsonl').open('x') as f:
                for end in range(4,limit+1,4):
                    jobs=[pool.submit(four,x,k,conf['streams'][i],streams[i],label,end) for i,x in enumerate(X)]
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
                    shift=np.mean(np.asarray(buf)[:,:,0],axis=0)-np.mean([target(label,n) for n in range(end-999,end+1)]);buf=[]
                    old=k
                    if label=='settle' and end<=60000:
                        if end>40000:applied.append(k)
                        if end<60000:k=float(k+np.clip(.0005*shift.mean(),-.003,.003))
                        else:
                            check(len(applied)==20,'freeze window')
                            k=math.fsum(applied)/20
                            d.write(run/'frozen.json',dict(cp=cp(k),applied=applied,after=end))
                            log('Frozen for last 240k settling and measurement',cp(k))
                    write(offsets,dict(phase=label,end=end,offsets=shift.tolist(),used=old,next_k4=k))
            endpoint=folder/('block_%08d'%limit)/'verified.json'
            d.write(folder/'complete.json',dict(end=limit,profiles=sha(folder/'profiles.jsonl'),endhash=sha(endpoint),cp=cp(k)))
            prev=read(endpoint)
            check((label=='ramp' or read(run/'frozen.json')['cp']==list(cp(k))) and verify()==conf,'freeze integrity')
            log('Finished',label,limit)
    d.write(run/'complete.json',dict(end=200000,discard=316000,cp=cp(k),volume=sha(run/'volume.jsonl'),seconds=time.monotonic()-tic))
    log('Both finished. Scoring frozen window.')
    import grade3
    grade3.main()
    log('Scores saved.')
if __name__=='__main__':
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    if sys.argv[1:]==['--prepare']:prepare()
    elif sys.argv[1:]==['--start']:
        with (base/'grow3.lck').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            start()
    else:print('Choose --prepare or --start')
