"""Matched 50k study. Pilot rows 1-250 are warmup for exchange. Mirror them for control."""
import sys,os,json,datetime,ctypes,msvcrt,subprocess as sp,shutil
import driver as d
from pathlib import Path
import monitor
here=d.home
pilot=d.archive.parent/'exchange5_Xpilot01'
source=pilot/'block_00000250'
first=250
stop=first+12500
names=['X50k01','O50k01']
folders=[d.archive.parent/('exchange5_'+n) for n in names]
def read(p):return json.loads(p.read_bytes())
def log(*args):print(datetime.datetime.now().astimezone().isoformat(timespec='seconds'),*args,flush=True)
def check(ok,reason):
    if not ok:raise RuntimeError(reason)
def verify_checkpoint(p,epoch):
    m=read(p/'verified.json')
    check(m['epoch']==epoch and m['signature']==d.signature() and sorted(i['state']['id'] for i in m['items'])==list(range(4)),'checkpoint mismatch')
    for i in m['items']:check(d.sha(p/i['file'])==i['sha256'],'checkpoint digest')
    return m
def plan():
    d.safety()
    check(not any(p.exists() for p in folders),'destination exists')
    check(shutil.disk_usage(pilot).free>16*1024**3,'space')
    p=read(pilot/'design.json')
    check(p['signature']==d.signature() and p['lams']==list(d.LAM) and p['target']==2 and p['first']==0 and p['stop']==first,'pilot design')
    check(p['cp']==list(d.CP) and p['attempts']==d.ATTEMPTS==4*112640,'couplings')
    paths=[here/'fresh8171.json',d.archive/'C40/pilot.json',here/'fresh3299.json',d.archive/'C15/pilot.json']
    check(p['starts']==[dict(path=str(f),sha256=d.sha(f)) for f in paths],'input mismatch')
    verify_checkpoint(source,first)
    return p
def handoff():
    p=plan()
    d.write(here/'paired_50k_design.json',dict(pilot=p,folders=list(map(str,folders)),start_after=first,last=stop,reference_sweeps=(stop-first)*4,
        comparisons=['same settings and starts, separate random streams','track geometry by walker across swaps','only target slot 2 vs all zero-bias controls for direct target measurements','inspect inherited peak persistence, band crossings and approach from different starts','no equilibrium or scaling claim from this comparison alone']))
    log('Verified pilot, four original input hashes and settings. Exchange first, ordinary second.',stop)
    for j,(name,out) in enumerate(zip(names,folders)):
        d.safety()
        check(not (here/'HOLD_paired_50k').exists(),'on hold')
        check(p['signature']==d.signature(),'engine changed')
        cmd=[sys.executable,'-B','-u','driver.py',name,str(stop)]+(['--control'] if j else ['--resume',str(source)])
        with (here/(name+'.log')).open('xb') as stdout,(here/(name+'.err')).open('xb') as stderr:
            child=sp.Popen(cmd,cwd=here,stdin=sp.DEVNULL,stdout=stdout,stderr=stderr,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
            log(name,'running',child.pid)
            check(child.wait()==0,'driver failed '+name)
        q=read(out/'design.json')
        check(all(p[k]==q[k] for k in ('signature','starts','cp','attempts','target')),'not matched')
        check(q['first']==(0 if j else first) and q['stop']==stop and q['lams']==([0.]*4 if j else p['lams']),'protocol mismatch')
        verify_checkpoint(out/('block_%08d'%stop),stop)
        if (out/'STOP').exists():raise RuntimeError('stop requested')
        result=monitor.summary(monitor.stream(out,first),2)
        check(result['epochs']==stop-first,'missing epochs')
        d.write(out/'summary50k.json',result)
        log(name,'complete and audited',result['epochs'])
    log('Both runs complete. No extension.')
    sp.run([sys.executable,'-B','compare_50k.py'],cwd=here,check=True)
if __name__=='__main__':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    if sys.argv[1:]==['--check']:plan();log('preflight passed')
    elif sys.argv[1:]==['--start']:
        with (here/'paired_50k.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            handoff()
    else:raise SystemExit('expected --check or --start')
