"""One-shot 200k -> 250 epoch exchange pilot. Never resumes or extends H."""
import sys,os,time,json,datetime,subprocess as sp,msvcrt,ctypes,psutil
from pathlib import Path
import driver as d
import monitor
start=800800
end=start+200000
name='Xpilot01'
epochs=250
home=d.home
base=home.parent
out=d.archive.parent/('exchange5_'+name)
def read(p):return json.loads(p.read_bytes())
def log(*args):print(datetime.datetime.now().astimezone().isoformat(timespec='seconds'),*args,flush=True)
def require(ok,why):
    if not ok:raise RuntimeError(why)
def workers():
    return [p.pid for p in psutil.process_iter(['name']) if (p.info['name'] or '').lower() in ('cdt4z.exe','cdt4.exe')]
def manifests():
    jobs={}
    for key in ('manifest.json','replicas.json'):
        r=read(base/key)
        require(Path(r['directory'])==d.archive,'wrong workspace')
        jobs.update(r['jobs'])
    require(set(jobs)=={'C40','C40B','C15','C15B'},'four starts required')
    return jobs
def preflight():
    require(not out.exists(),'destination already reserved')
    v=read(home/'validation.json')
    require(v['ok'] and v['signature']==d.signature(),'build verification failed')
    require(d.TARGET==2 and d.LAM[2]==0 and d.ATTEMPTS==450560,'pilot parameters')
    for key in ('fresh8171.json','fresh3299.json'):
        require(d.sha(home/key)==v['fresh'][key]['hash'],'fresh geometry changed')
    for n,j in manifests().items():
        cfg=read(d.archive/n/'cfg.json')
        require(cfg==j['cfg'] and cfg['to_sweep']==end,'H plan changed '+n)
        require(d.sha(d.archive/n/'pilot.json')==j['sha256'],'H input changed '+n)
def completed(folder,expected):
    events=[json.loads(s) for s in (folder/'log.jsonl').read_bytes().splitlines() if s.strip()]
    last=events[-1]
    require(last['event']=='end' and last['status']=='complete' and last['sweep']==expected,'incomplete '+folder.name)
    audits=[e for e in events if e['event']=='audit']
    require(audits and audits[-1]['sweep']==expected and audits[-1]['links_checked'],'missing final audit '+folder.name)
    require(all(e['ok'] and e['verify_ok'] and e['born_ok'] and not e['foliation_bad_triangles'] and not e['same_side_tetrahedra'] and (not e['links_checked'] or not e['link_failures']) for e in audits),'bad audit '+folder.name)
    require(read(folder/'stats.json')['sweep']==expected,'incomplete stats '+folder.name)
    s=read(folder/'state.json')
    require(s['meta']['sweep']==expected and s['K']==80 and len(s['pent'])==last['N4'] and len(s['vtime'])==last['N0'],'wrong checkpoint '+folder.name)
    return last['sweep']
def check():
    preflight()
    for n in ('C40','C15'):
        p=Path(manifests()[n]['start']).parent
        require(completed(p,start)==start,'terminal format')
        try:completed(p,end)
        except RuntimeError as e:require('incomplete' in str(e),'unexpected terminal format')
        else:raise RuntimeError('early launch possible')
    log('Preflight verified. Archived completions passed. Short histories refused. Current workers',workers())
def launch():
    preflight()
    log('ARMED. Wait for complete 200000 sweeps on all four H histories. No extension. Pilot only.',name,epochs)
    while True:
        if (home/'HOLD_Xpilot01').exists():
            log('Held by file, exiting before launch');return
        live=workers()
        if not live:break
        log('Waiting for H workers',live)
        time.sleep(60)
    preflight()
    for n in manifests():
        log(n,'verified final sweep',completed(d.archive/n,end))
    d.safety()
    if (home/'HOLD_Xpilot01').exists():
        log('Held by file, exiting before launch');return
    log('Starting',name,'four slots',epochs,'epochs')
    cmd=[sys.executable,'-B','-u','driver.py',name,str(epochs)]
    child=sp.Popen(cmd,cwd=home,stdin=sp.DEVNULL,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
    log('Pilot process',child.pid)
    require(child.wait()==0,'exchange exit status '+str(child.returncode))
    plan=read(out/'design.json')
    require(plan['lams']==list(d.LAM) and plan['target']==2 and plan['stop']==epochs and plan['signature']==d.signature(),'wrong design')
    summary=monitor.summary(monitor.stream(out,0),2)
    require(summary['epochs']==epochs,'pilot stopped early')
    final=out/('block_%08d'%epochs)
    verified=read(final/'verified.json')
    require(verified['epoch']==epochs and len(verified['items'])==4 and all(d.sha(final/t['file'])==t['sha256'] for t in verified['items']),'final checkpoint')
    d.write(out/'pilot_summary.json',summary)
    log('Pilot complete. Nothing further queued.',out)
if __name__=='__main__':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    if sys.argv[1:]==['--check']:check()
    elif sys.argv[1:]==['--arm']:
        with (home/'Xpilot01.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            launch()
    else:raise SystemExit('Expected --arm or --check')
