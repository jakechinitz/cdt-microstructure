"""Fresh launch only. Two archived r=5 pilot endpoints. No queued follow-on."""
from pathlib import Path
import hashlib,sys,subprocess as sp,json,shutil,datetime
here=Path(__file__).resolve().parent
base=here.parent/'Sampler speed'/'16384'
pilot=base/'recovery8192'/'pilot5'
work=Path('C:/cdt_phase_test/r5_200k_2026-12-27')
exe=work.parent/'cdt4z.exe'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
    with p.open('x') as f:json.dump(x,f,indent=2)
def read(p):return json.loads(p.read_bytes())
def check():
    assert (base/'production/PAUSE').exists() and (base/'recovery8192/PAUSE').exists()
    assert not work.exists() and shutil.disk_usage(work.parent).free>10*2**30
    assert sha(exe)==read(pilot/'queue.json')['sha256']==read(here.parent/'Ratio from premises/r5_staged/seeds.json')['engine']
    pp=read(pilot/'pilot_only_complete.json')['pilots']
    assert [p['name'] for p in pp]==['C40','C15']
    jobs={}
    for p in pp:
        n=p['name']
        d=pilot/p['folder']
        origin=d/'state.json'
        assert sha(origin)==p['state_sha256'] and p['end']==800800
        cfg=read(d/'cfg.json')
        assert cfg==read(here.parent/'Ratio from premises/r5_staged'/(n+'.pilot.template.json'))
        cfg['couplings']['k4']=p['final_k4']
        s=read(origin)
        assert s['meta']['sweep']==800800 and s['K']==80 and s['meta']['couplings']==cfg['couplings']
        assert s['extra']['born_k4']==p['final_k4'] and len(s['extra']['born_hist'])==40 and s['extra']['cdt4_engine']['rng_state']
        assert len(s['pent'])==p['N41']+p['N32'] and len(s['vtime'])==p['N0']
        del s
        cfg.update(input='pilot.json',reseed=False,resume_if_exists=True,to_sweep=1000800)
        jobs[n]=dict(start=str(origin),sha256=p['state_sha256'],cfg=cfg)
    return jobs
def start():
    jobs=check()
    work.mkdir()
    for n,j in jobs.items():
        d=work/n
        d.mkdir()
        shutil.copyfile(j['start'],d/'pilot.json')
        assert sha(d/'pilot.json')==j['sha256']
        save(d/'cfg.json',j['cfg'])
    save(here/'manifest.json',dict(directory=str(work),engine=str(exe),engine_hash=sha(exe),jobs=jobs))
    for n in jobs:
        d=work/n
        with (d/'stdout.log').open('xb') as out,(d/'stderr.log').open('xb') as err:
            proc=sp.Popen([str(exe),'born','cfg.json'],cwd=d,stdin=sp.DEVNULL,stdout=out,stderr=err,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
        save(here/(n+'_process.json'),dict(pid=proc.pid,start=datetime.datetime.now().isoformat(),name=n))
        print(n,proc.pid,flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['start']:start()
    elif sys.argv[1:]==['check']:print(list(check()))
    else:raise SystemExit('check or start')
