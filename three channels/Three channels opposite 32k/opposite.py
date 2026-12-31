"""Separate 32k fork experiment. All production input paths read-only."""
import os,sys,json,datetime as dt,time,secrets,shutil,msvcrt
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.dont_write_bytecode=True
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'Three channels grown 32k'))
import grow3 as G
from grow3 import d,check,sha,read,psutil,np,write,log,p
import grade3 as grade
source=G.run
data=source/'measurement'
seedpath=data/'block_00180000'
out=p/'ordinary3_Opposite32k01'
LOCK=here/'PLAN.json'
names=['LowA','LowB','HighA','HighB']
K=.9270718249999998
CP=[2.20205311516,.326138328034,K,.001,32000.]
finish=200000
def design():
    c=G.verify();d.safety()
    check(c==read(source/'design.json') and read(source/'launch.json')['lock']==sha(G.LOCK),'original launch')
    check(list(G.cp(K))==read(source/'frozen.json')['cp']==CP and G.attempts(32000)==56320,'exact couplings')
    v=read(seedpath/'verified.json')
    check(v['epoch']==180000 and v['signature']==c['signature']==d.signature(),'source mismatch')
    files=[here/f for f in ('PROTOCOL.md','opposite.py','analysis32.py')]
    files+=[G.LOCK,source/'frozen.json',source/'launch.json',seedpath/'verified.json',Path(grade.S.__file__),Path(grade.A.__file__)]
    files+=[here.parent/'H coarse gravity'/f for f in ('hump_metrics.py','spatial.py','point_union.py','dual.py','contrast.py')]
    for i,u in enumerate(v['items']):
        check(u['file']==str(i)+'.npz' and u['state']['id']==i and sha(seedpath/u['file'])==u['sha256'],'source snapshot')
        files.append(seedpath/u['file'])
    return dict(inputs={str(f):sha(f) for f in files},parent_seeds=c['streams'],signature=d.signature(),parent=str(seedpath),
                period=40,names=names,source_ids=[0,0,1,1],cp=CP,attempts=56320,sweeps=finish,exchange=False)
def load(i):
    v=read(seedpath/'verified.json')['items'][i]
    path=seedpath/v['file'];g=d.load_start(path);g.audit()
    m=g.info();x=dict(id=i,g=g,m=m,q=d.score(m))
    check(d.state(x)==v['state'] and g.counts()[0]==40,'source state')
    with np.load(path,allow_pickle=False) as a:
        check(all(np.array_equal(a[k],arr) for k,arr in zip('hvp',g.pack())),'packed order')
    return x
def replay(conf):
    v=read(seedpath/'verified.json')
    with open(data/'profiles.jsonl','rb') as f:
        for j,line in enumerate(f,1):
            if j==45000:check(json.loads(line)['slots']==[z['state'] for z in v['items']],'handoff profiles')
            if j==45001:
                exp=json.loads(line);break
    check(exp['sweeps']==180004 and exp['k4']==K,'replay timing')
    for i in range(2):
        x=load(i)
        _,u,t=G.four(x,K,conf['parent_seeds'][i],v['streams'][i],'measurement',180004)
        check(d.state(x)==exp['slots'][i] and u==[q[i] for q in exp['counts']] and t==exp['stats'][i],'replay mismatch')
    log('Source replay passed')
def prepare():
    check(__debug__ and not out.exists() and not LOCK.exists(),'already allocated')
    conf=design()
    replay(conf)
    import analysis32
    analysis32.preflight()
    seeds=[1+secrets.randbelow(2**60) for _ in names]
    check(len(set(seeds+conf['parent_seeds']))==6,'seed reuse')
    X=[]
    for k,i in enumerate(conf['source_ids']):
        x=load(i);x['id']=k;X.append(x)
    # Verify the frozen source for each branch, plus deterministic restart in memory.
    test_streams=[]
    for idx,x in enumerate(X):
        c1=G.four(x,K,seeds[idx],'','measurement',4)
        test_streams.append(c1[0]);x['g'].audit()
        y=load(idx//2);y['id']=idx
        c2=G.four(y,K,seeds[idx],'','measurement',4)
        check(c1==c2 and d.state(x)==d.state(y),'stream restart')
        check(all(np.array_equal(r,t) for r,t in zip(x['g'].pack(),y['g'].pack())),'state restart')
    check(len(set(test_streams))==4,'duplicate random state')
    plan=dict(config=conf,locked=dt.datetime.now().astimezone().isoformat(),seeds=seeds,
              passed=['reload','recorded 4-sweep replay','per-stream reproducibility','score and geometry readers'])
    d.write(LOCK,plan)
    with open(here/'PLAN.sha256','x') as f:f.write(sha(LOCK)+'  PLAN.json\n')
    log('Registered',sha(LOCK))
def verify():
    check(__debug__ and sha(LOCK)==(here/'PLAN.sha256').read_text().split()[0],'registration')
    c=read(LOCK)
    check(c['config']==design() and len(set(c['seeds']+c['config']['parent_seeds']))==6,'changed design or seed')
    return c
def stopped():
    return any((f/'STOP').exists() for f in (here,out,source,G.base))
def other_workers():
    found=[]
    for proc in psutil.process_iter(['name','pid']):
        if proc.pid==os.getpid() or not (proc.info['name'] or '').lower().startswith('python'):continue
        try:args=[Path(t).name.lower() for t in proc.cmdline()]
        except (psutil.AccessDenied,psutil.NoSuchProcess):continue
        if set(args)&{'grow3.py','pair.py','driver.py','ordinary200k.py','paired_50k.py','pair16_v2.py','continue16_frozen.py','grow_fresh32.py','opposite.py'}:found.append(proc.pid)
    return found
def completed():
    f=next(source.glob('score_*/results.json'),None)
    if not f or not (source/'complete.json').exists():return None
    u=read(f);e=read(source/'complete.json');m=read(data/'complete.json')
    check(u['locked']==sha(G.LOCK) and set(u['branches'])=={'web1','web2'} and isinstance(u['both_meet_marks'],bool),'parent score')
    check(m['end']==e['end']==200000 and m['cp']==e['cp']==CP,'parent end')
    check(m['profiles']==sha(data/'profiles.jsonl') and m['endhash']==sha(data/'block_00200000'/'verified.json') and e['volume']==sha(source/'volume.jsonl'),'parent integrity')
    return dict(score=str(f),score_hash=sha(f),passed=u['both_meet_marks'])
def launch(proof):
    c=verify();check(not out.exists() and not stopped() and not other_workers(),'blocked launch')
    check(shutil.disk_usage(p).free>12*2**30,'disk space')
    X=[]
    for k,i in enumerate(c['config']['source_ids']):
        x=load(i);x['id']=k;X.append(x)
    streams=['']*4;gen=np.random.default_rng(32180000)
    out.mkdir();d.write(out/'design.json',c)
    d.write(out/'launch.json',dict(pid=os.getpid(),time=dt.datetime.now().astimezone().isoformat(),lock=sha(LOCK),previous=proof))
    folder=out/'paths';folder.mkdir()
    z=read(d.checkpoint(folder,0,X,streams,gen)/'verified.json')
    orig=read(seedpath/'verified.json')['items']
    for i,b in enumerate(z['items']):
        check(b['sha256']==orig[i//2]['sha256'] and b['state']==dict(orig[i//2]['state'],id=i),'copy mismatch')
    log('Four streams started',names,out)
    tic=time.monotonic()
    with ThreadPoolExecutor(4) as pool,open(folder/'profiles.jsonl','x') as f:
        for t in range(4,finish+1,4):
            tasks=[pool.submit(G.four,x,K,c['seeds'][i],streams[i],'measurement',t) for i,x in enumerate(X)]
            rr=[task.result() for task in tasks]
            streams=[r[0] for r in rr]
            check(len(set(streams))==4 and all(len(s)==64 for s in streams),'duplicate streams')
            write(f,dict(sweeps=t,k4=K,counts=[list(q) for q in zip(*[r[1] for r in rr])],
                        slots=[d.state(x) for x in X],stats=[r[2] for r in rr]))
            if t%100:continue
            stop=stopped()
            if t%1000==0 or stop:d.checkpoint(folder,t,X,streams,gen)
            if t==100 or t%500==0:log('sweep',t,'elapsed_s',round(time.monotonic()-tic,1),'N41',[x['m']['N41'] for x in X])
            if stop:log('Stop requested',t);return
    check(c==verify(),'integrity')
    d.write(out/'complete.json',dict(end=t,profiles=sha(folder/'profiles.jsonl'),last=sha(folder/'block_00200000'/'verified.json'),seconds=time.monotonic()-tic))
    log('Completed paths, checking and scoring')
    import analysis32
    analysis32.score()
    log('Report saved')
def queue():
    check(not out.exists() and not stopped(),'already started or stop')
    verify()
    pid=read(source/'launch.json')['pid']
    log('Waiting for original pair to finish and save both scores',pid)
    deadline=time.monotonic()+12*3600
    while time.monotonic()<deadline:
        if stopped():log('Queue stopped');return
        if not psutil.pid_exists(pid):
            done=completed()
            check(done is not None,'original sampler ended without score')
            if not other_workers():return launch(done)
            log('Waiting for sampler slots')
        time.sleep(30)
    raise RuntimeError('Queue timeout')
if __name__=='__main__':
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    if sys.argv[1:]==['prepare']:prepare()
    elif sys.argv[1:]==['queue']:
        with open(here/'queue.lck','a+b') as guard:
            msvcrt.locking(guard.fileno(),msvcrt.LK_NBLCK,1)
            queue()
    elif sys.argv[1:]==['check']:verify();log('Plan verified',completed(),other_workers())
