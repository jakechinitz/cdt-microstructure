"""Additional 200k sweeps from each original pilot, two independent new seeds."""
from launch import here,work,exe,base,read,save,sha,sp,datetime,shutil,sys
def start():
    p=read(here/'manifest.json')
    assert sha(exe)==p['engine_hash']
    assert not (here/'replicas.json').exists()
    assert shutil.disk_usage(work).free>8*2**30
    assert all((base/f/'PAUSE').is_file() for f in ['production','recovery8192'])
    jobs={}
    for old,seed in [('C40',59123),('C15',59124)]:
        n=old+'B'
        j=p['jobs'][old]
        src=work/old/'pilot.json'
        cfg=read(work/old/'cfg.json')
        assert cfg==j['cfg'] and sha(src)==j['sha256']
        assert not (work/n).exists() and not (work/old/'STOP').exists()
        s=read(src)
        assert s['meta']['couplings']==cfg['couplings'] and s['extra']['born_k4']==cfg['couplings']['k4']
        assert s['meta']['sweep']==800800 and cfg['to_sweep']==1000800 and s['K']==80
        # The first k4 update uses only the final 20 of 40 new observations.
        assert cfg['segment']==40 and s['meta']['sweep']%40==0
        del s
        cfg.update(seed=seed,reseed=True)
        assert {k for k in cfg if cfg[k]!=j['cfg'][k]}=={'seed','reseed'}
        jobs[n]=dict(start=str(src),sha256=j['sha256'],cfg=cfg)
    assert len({v['cfg']['seed'] for v in [*jobs.values(),*p['jobs'].values()]})==4
    for n,j in jobs.items():
        d=work/n
        d.mkdir()
        shutil.copyfile(j['start'],d/'pilot.json')
        assert sha(d/'pilot.json')==j['sha256']
        save(d/'cfg.json',j['cfg'])
    save(here/'replicas.json',dict(p,jobs=jobs))
    for n in jobs:
        d=work/n
        with (d/'stdout.log').open('xb') as out,(d/'stderr.log').open('xb') as err:
            proc=sp.Popen([str(exe),'born','cfg.json'],cwd=d,stdin=sp.DEVNULL,stdout=out,stderr=err,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
        save(here/(n+'_process.json'),dict(pid=proc.pid,start=datetime.datetime.now().isoformat(),name=n))
        print(n,proc.pid,flush=True)
def monitor():
    import observe
    observe.manifest=read(here/'replicas.json')
    with (work/'replica_observer.lock').open('a+b') as lock:
        observe.msvcrt.locking(lock.fileno(),observe.msvcrt.LK_NBLCK,1)
        observe.main()
if __name__=='__main__':
    if sys.argv[1:]==['start']:start()
    elif sys.argv[1:]==['monitor']:monitor()
    else:raise SystemExit('start or monitor')
