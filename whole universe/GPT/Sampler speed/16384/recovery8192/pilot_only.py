"""R5 pilot only. Both pause files remain present, no route to production."""
import pilot_queue as p
from pilot_queue import r,q,root,Path,save,json,sha,msvcrt,ThreadPoolExecutor,sp,os,time,sys
def verify_holds():
    assert r.hold.read_bytes()==r.mark
    assert (r.home/'PAUSE').read_text().strip()=='Recovery on hold for immediate r5 pilots per Jake 20261227'
    assert not any((d/'PAUSE').exists() for d in (root,q.here,q.prev,q.prev/'production',q.base_main,q.base_main/'Twenty'))
    assert (r.replay/'PAUSE').exists()
    assert not any(q.root.glob('*/block_*.json'))
def preflight():
    verify_holds();p.verify_inputs()
    assert q.shutil.disk_usage(root).free>6*2**30
    assert not (root/'finished.json').exists()
    assert len(p.names)==2
    assert not any(root.glob('C[14][05]_*'))
    assert not any((root/(a+'.json')).exists() for a in p.names)
def pilot(a):
    verify_holds()
    d=root/(a+'_'+str(time.time_ns()));d.mkdir()
    save(d/'cfg.json',p.cfg(a).read_bytes())
    q.log(a,'pilot only',d.name)
    with (d/'console.log').open('xb') as stdout,(d/'driver.err').open('xb') as stderr:
        sp.run([str(p.engine),'born','cfg.json'],cwd=d,stdout=stdout,stderr=stderr,stdin=sp.DEVNULL,
            creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,check=True)
    v=p.validate(a,d)
    save(root/(a+'.json'),json.dumps(v,indent=1).encode());q.log('verified',v)
    return v
def main():
    with (q.root/'controller.lock').open('a+b') as f:
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        preflight()
        state={}
        for a in r.seeds:
            source,t=r.restore(a,deep=True)
            assert t==108000
            state[a]=dict(end=t,state=str(source),sha256=sha(source))
        save(root/'recovery_hold.json',json.dumps(state,indent=1).encode())
        q.log('four stops verified',os.getpid())
        with ThreadPoolExecutor(2) as pool:results=list(pool.map(pilot,p.names))
        p.verify_inputs();verify_holds()
        save(root/'pilot_only_complete.json',json.dumps(dict(pilots=results,next='hold'),indent=1).encode())
        q.log('Both pilots complete. Recovery and production remain paused.')
if __name__=='__main__':
    if sys.argv[1:]==['start']:main()
    elif sys.argv[1:]==['check']:preflight();print('Pilot inputs and holds verified')
    else:raise SystemExit('use check or start')
