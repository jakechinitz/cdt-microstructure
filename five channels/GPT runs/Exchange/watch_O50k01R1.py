"""Recovery of interrupted ordinary control, retaining original logs and checkpoint."""
from paired_50k import *
import compare_50k
old=folders[1]
restart=1200
src=old/('block_%08d'%restart)
newname='O50k01R1'
new=old.parent/('exchange5_'+newname)
import time, psutil
def ready():
    history=list(monitor.stream(old,0))
    check([v['epoch'] for v in history]==list(range(1,1233)),'unexpected history length')
    return history
def same(a,b):
    return {k:v for k,v in a.items() if k!='seconds'}=={k:v for k,v in b.items() if k!='seconds'}
def recover():
    history=ready()
    process=psutil.Process(66012)
    check('driver.py' in process.cmdline() and newname in process.cmdline(),'unexpected PID')
    log('Watching existing worker',process.pid)
    while process.is_running():
        if (new/'exchange.jsonl').exists():
            with (new/'exchange.jsonl').open() as f:
                rows=[json.loads(line) for line in __import__('itertools').islice(f,32) if line.endswith('\n')]
            if len(rows)==32:
                matched=all(same(a,b) for a,b in zip(history[restart:],rows))
                log('all 32 replayed epochs identical apart from elapsed time',matched)
                break
        time.sleep(4)
    process.wait()
    verify_checkpoint(new/('block_%08d'%stop),stop)
    q=read(new/'design.json')
    check(q['first']==restart and all(q[k]==read(old/'design.json')[k] for k in ('cp','signature','seeds','starts','attempts','target','lams','stop')),'recovery changed the design')
    # Expose the continuous record to the existing analysis code without editing inputs.
    original=monitor.stream
    def stitched(p,after):
        if p==new:
            for v in history[:restart]:
                if v['epoch']>after:yield v
        yield from original(p,after)
    monitor.stream=stitched
    result=monitor.summary(stitched(new,first),2)
    check(result['epochs']==stop-first,'length')
    d.write(new/'summary50k.json',result)
    report=dict(exchange=compare_50k.analyze(folders[0],first,stop),ordinary=compare_50k.analyze(new,first,stop))
    report['notes']=['Control concatenates O50k01 through epoch 1200 and O50k01R1 thereafter. Excludes downtime, repeated work and first 250 warmup epochs.','Only unbiased slots estimate the target. Band crossings are exploratory.']
    d.write(here/'comparison_50k.json',report)
    log('Verified and compared. No further runs.')
if __name__=='__main__' and sys.argv[1:]==['--watch']:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    with (here/'paired_50k.lock').open('a+b') as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        recover()
