"""Locked two-lane queue. Requires the signed-off terminal 32k score and worker exit."""
from engine64 import *
def status_stop():
    return any((path/'STOP').exists() for path in [RUN,HERE,o.here,o.out,G.base,G.run])
def storage():
    free=shutil.disk_usage(p).free
    check(free>60*2**30,'insufficient space for both histories')
    return free
def blocked():
    return o.other_workers()
def files():
    return [HERE/x for x in ['engine64.py','queue64.py','review64.py','validation.json']]+[
        FAST/'fast.py',FAST/'test2.dll.json',FAST/'test2.dll',PARENT/'verified.json',PRIOR,o.out/'launch.json',
        o.data/'complete.json',o.source/'design.json',o.LOCK,o.here/'analysis32.py',o.here/'opposite.py',
        G.base/'grow3.py',G.base/'grade3.py',Path(a.grade.S.__file__),Path(a.grade.A.__file__),
        Path(grade.S.rule.__file__),Path(grade.S.rule.a.__file__),Path(grade.V.__file__),
        Path(grade.V.M.__file__),Path(sys.modules['clearance'].__file__)]
def design():
    seeds=check_parent()
    tests=read(HERE/'validation.json')
    check(tests['engine']==identity() and tests['checkpoint'] and tests['scoring'] and len(tests['tests'])==6,'test file')
    check(all(s['exact'] and s['profiles'] and s['restart'] and s['audits'] for s in tests['tests']),'test results')
    check([s['label'] for s in tests['tests']]==['test32','ramp']*2+['settle']*2,'tests')
    return dict(engine=identity(),files={str(k):sha(k) for k in files()},
        parent=str(PARENT),streams=seeds,sources=read(G.LOCK)['origins'],period=40,cp_start=list(cp(K,32000)),
        target=64000,attempts=G.attempts(64000),phases=dict(PHASES),score_last=100000,
        exchange=False,transfers=False,predecessor=str(o.out),predecessor_pid=read(o.out/'launch.json')['pid'],
        successor=str(RUN))
def verify():
    check(__debug__ and sha(LOCK)==(HERE/'PLAN.sha256').read_text().split()[0],'plan lock')
    v=read(LOCK)
    check(v['config']==design(),'altered plan or input')
    return v
def prepare():
    check(not RUN.exists() and not LOCK.exists() and not status_stop(),'already allocated or stopped')
    storage()
    c=design()
    d.write(LOCK,dict(locked=now(),config=c))
    with (HERE/'PLAN.sha256').open('x') as f:f.write(sha(LOCK)+'  PLAN.json\n')
    verify()
    log('Locked and verified',sha(LOCK))
def prior():
    home=o.out
    if not all((home/name).is_file() for name in ['complete.json','results.json','REPORT.md']):return None
    done=read(home/'complete.json')
    end=home/'paths'/'block_00200000'/'verified.json'
    check(done['end']==200000 and done['last']==sha(end) and done['profiles']==sha(home/'paths'/'profiles.jsonl'),'predecessor integrity')
    report=read(home/'results.json')
    check(set(report)==set(o.names) and all(len(q['blocks'])==10 and len(q['halves'])==2 and 'gravity' in q for q in report.values()),'incomplete prior score')
    return {f:sha(home/f) for f in ['complete.json','results.json','REPORT.md']}
def batch(X,k,seeds,streams,label,end,pool):
    jobs=[pool.submit(four,x,k,seeds[i],streams[i],label,end) for i,x in enumerate(X)]
    r=[j.result() for j in jobs]
    ss=[u[0] for u in r]
    check(len(set(ss))==2 and all(len(s)==64 for s in ss),'streams')
    return ss,dict(sweeps=end,k4=k,counts=[list(t) for t in zip(*[v[1] for v in r])],
                   slots=[d.state(x) for x in X],stats=[v[2] for v in r])
def run(c,prev_score):
    check(verify()==c and not RUN.exists() and not status_stop(),'launch prerequisites')
    check(prior()==prev_score and prev_score and not blocked(),'predecessor or worker conflict')
    storage()
    seeds=c['config']['streams']
    X,streams,gen=unpack(PARENT)
    prev=read(PARENT/'verified.json')
    check(not status_stop() and not blocked(),'stop or worker before launch')
    RUN.mkdir()
    d.write(RUN/'design.json',c)
    d.write(RUN/'launch.json',dict(pid=os.getpid(),when=now(),lock=sha(LOCK),previous=prev_score))
    tic=time.monotonic();k=K;applied=[]
    log('Two fast ordinary paths started',RUN)
    with ThreadPoolExecutor(2) as pool,(RUN/'volume.jsonl').open('x') as vf:
        for label,limit in PHASES:
            folder=RUN/label;folder.mkdir()
            opening=checkpoint(folder,0,X,streams,gen)
            check(all(opening[t]==prev[t] for t in ['items','streams','random']),'handoff')
            start=time.monotonic();buf=[]
            with (folder/'profiles.jsonl').open('x') as f:
                for end in range(4,limit+1,4):
                    streams,row=batch(X,k,seeds,streams,label,end,pool)
                    write(f,row);buf.extend(row['counts'])
                    if end%100:continue
                    stop=status_stop()
                    if end%1000==0 or stop:prev=checkpoint(folder,end,X,streams,gen)
                    if stop:log('Stop at checkpoint',label,end);return
                    if end==100 or not end%500:log(label,end,'seconds',round(time.monotonic()-start,2),'k4',k,'N41',[s['N41'] for s in row['slots']])
                    if end%1000:continue
                    check(shutil.disk_usage(p).free>6*2**30,'disk reserve')
                    shift=np.mean(np.asarray(buf)[:,:,0],axis=0)-np.mean([schedule(label,n) for n in range(end-999,end+1)])
                    buf=[];old=k;k=update(label,end,shift,k,applied)
                    write(vf,dict(phase=label,end=end,offsets=shift.tolist(),used=old,next_k4=k))
                    if label=='settle' and end==60000:
                        d.write(RUN/'frozen.json',dict(cp=cp(k),applied=applied,after=end))
                        log('Common volume coupling frozen',k)
            endpoint=folder/f'block_{limit:08d}'
            d.write(folder/'complete.json',dict(end=limit,profiles=sha(folder/'profiles.jsonl'),endhash=sha(endpoint/'verified.json'),cp=cp(k)))
            check((label=='ramp' or read(RUN/'frozen.json')['cp']==list(cp(k))) and verify()==c,'settings')
            if label=='ramp':
                # Check actual fully grown states without advancing the production generators.
                tests=[replay(arr(endpoint/f'{i}.npz'),seeds[i],streams[i],'settle',k,i) for i in range(2)]
                d.write(RUN/'actual_replay.json',tests)
                log('Both actual 64k copies matched the reference')
            log('Finished',label,limit)
    d.write(RUN/'complete.json',dict(end=200000,discard=632000,cp=cp(k),volume=sha(RUN/'volume.jsonl'),seconds=time.monotonic()-tic))
    log('Completed both paths. Verifying and scoring')
    import review64
    review64.score()
    log('Report saved')
def queue():
    check(not RUN.exists() and not status_stop(),'already started or stop')
    c=verify()
    pid=c['config']['predecessor_pid']
    storage()
    log('Waiting for 32k completion, locked score and process exit',pid,'queue pid',os.getpid(),sha(LOCK))
    waited=0
    while True:
        if status_stop():log('Launch canceled by STOP');return
        if not psutil.pid_exists(pid):
            h=prior()
            check(h is not None,'32k exited without its four-path report, holding 64k')
            if not blocked():return run(c,h)
            if waited%20==0:log('Waiting for other workers',blocked())
        if waited and waited%20==0:log('Queue alive',pid,psutil.pid_exists(pid))
        time.sleep(30);waited+=1
if __name__=='__main__':
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    if sys.argv[1:]==['prepare']:prepare()
    elif sys.argv[1:]==['check']:
        c=verify()
        log('Verified',sha(LOCK),'previous running',psutil.pid_exists(c['config']['predecessor_pid']),'other workers',blocked(),'hold',status_stop(),'launched',RUN.exists())
    elif sys.argv[1:]==['queue']:
        with (HERE/'queue.lck').open('a+b') as guard:
            msvcrt.locking(guard.fileno(),msvcrt.LK_NBLCK,1)
            queue()
    else:raise SystemExit('Use prepare, check or queue')
