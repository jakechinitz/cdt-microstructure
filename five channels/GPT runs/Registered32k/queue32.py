"""One-shot 32k queue and rolling metric observer. Requires both completed 16k endpoints."""
from prepare32 import *
import time,psutil,os,msvcrt,traceback
sys.path.insert(0,str(large/'tools'))
import measure
sys.path.insert(0,str(root/'anchor_128k_2026-12-17'/'tools'))
import read_71_a4_revised as rev
manifest=here/'staged.json'
arm=here/'armed.json'
prior=31656
def stopped():
    return any(p.exists() for p in [here/'HOLD',dest/'HOLD',six/'STOP',here.parent/'Exchange/Fresh16k/STOP',*(dest/n/'STOP' for n in starts)])
def lockdata():
    return {str(p):sha(p) for p in [manifest,here/'prepare32.py',Path(__file__),here/'RUN32.md',six/'design.json',six/'common_frozen.json',Path(rev.__file__)]}
def validate():
    q=read(manifest)
    check(not stopped() and not (dest/'launch.json').exists(),'hold or already started')
    check(shutil.disk_usage(dest).free>10*1024**3,'disk capacity')
    check(set(q['jobs'])==set(starts) and q['ancestry']['independent_geometry_origins']==False,'ancestry')
    for path,h in q['source_hashes'].items():check(sha(Path(path))==h,'source mismatch '+path)
    for n,s in starts.items():
        p=dest/n;j=q['jobs'][n]
        check(j['base']==s and read(p/'cfg.json')==j['cfg'] and sha(p/'start.json')==j['sha256']==sha(Path(j['start'])),'stage mismatch')
        check(set(x.name for x in p.iterdir())=={'start.json','cfg.json','metrics','archive'} and not any((p/'metrics').iterdir()) and not any((p/'archive').iterdir()),'prior output')
        check(j['cfg']['to_sweep']==s+200000 and j['cfg']['couplings']['target_N41']==32000,'duration or target')
    return q
def check16(epoch):
    path=six/'measurement'/('block_%08d'%epoch)
    r=read(path/'verified.json')
    check(r['epoch']==epoch and r['signature']==read(six/'design.json')['signature'],'16k signature')
    check([x['state']['id'] for x in r['items']]==[0,1] and len(set(r['streams']))==2,'16k IDs')
    for x in r['items']:check(sha(path/x['file'])==x['sha256'],'16k hash')
    return r
def completed():
    if not (six/'complete.json').exists():return False
    r=read(six/'complete.json')
    check(r['end']==200000 and r['cumulative']==280000 and r['cp']==read(six/'common_frozen.json')['cp'],'16k finish')
    check(sha(six/'gates.jsonl')==r['gates'] and sha(six/'long.jsonl')==r['long'],'volume diagnostics')
    check(len(logrows(six/'gates.jsonl'))==40 and len(logrows(six/'long.jsonl'))==10,'16k windows')
    z=check16(200000)
    with (six/'measurement'/'profiles.jsonl').open('rb') as f:
        f.seek(-24000,2);row=json.loads(f.readlines()[-1])
    check(row['sweeps']==200000 and row['slots']==[j['state'] for j in z['items']],'endpoint mismatch')
    return True
def lanes():
    count=0
    for p in psutil.process_iter(['pid','name']):
        name=(p.info['name'] or '').lower()
        if name in ('cdt4z.exe','cdt4.exe'):count+=1
        if p.pid==os.getpid() or not name.startswith('python'):continue
        try:a={Path(x).name.lower() for x in p.cmdline()}
        except (psutil.AccessDenied,psutil.NoSuchProcess):continue
        if a & {'ordinary200k.py','continue16_frozen.py','pair16_v2.py','calibrate16.py'}:count+=2
        elif a & {'driver.py','paired_50k.py'}:count+=4
    return count
def metrics(n,raw):
    s=json.loads(raw);m=measure.full(s)
    since=m['sweep']-starts[n]
    check(0<=since<=200000 and s['K']==80 and m['N41']+m['N32']==m['N4'],'metric state')
    m.update(since=since,sha256=hashlib.sha256(raw).hexdigest(),k4=s['extra']['born_k4'])
    try:m['amplitude']=rev.amplitude(m)
    except ValueError:m['amplitude']=None
    return m
def observe(n,path):
    raw=path.read_bytes();m=metrics(n,raw)
    f=dest/n/'metrics'/(str(m['sweep'])+'.json')
    if f.exists():return m['since']
    if m['since']>0 and m['since']%10000==0:
        fp=dest/n/'archive'/f.name
        if not fp.exists():
            with fp.open('xb') as out:out.write(raw)
        check(sha(fp)==m['sha256'],'archive digest')
    write(f,m)
    with (here/(n+'_metrics.jsonl')).open('a') as ledger:ledger.write(json.dumps(m)+'\n')
    if m['since']%5000==0:say(n,'measured',m['since'],m['N41'],m['N32'])
    return m['since']
def start(q):
    check(completed() and not stopped() and lanes()<=2,'release conditions')
    write(dest/'launch.json',dict(time=now(),previous=read(six/'complete.json'),armed=sha(arm)))
    children={}
    for n in starts:
        p=dest/n
        with (p/'stdout.log').open('xb') as out,(p/'stderr.log').open('xb') as err:
            child=sp.Popen([str(exe),'born','cfg.json'],cwd=p,stdin=sp.DEVNULL,stdout=out,stderr=err,creationflags=flags)
        children[n]=child
        write(p/'process.json',dict(time=now(),pid=child.pid,config=sha(p/'cfg.json')))
        say('launched',n,child.pid)
    stamps={};summary={}
    for n in starts:observe(n,dest/n/'start.json')
    while children:
        for n,child in list(children.items()):
            p=dest/n;file=p/'state.json';rc=child.poll()
            if file.exists():
                stamp=file.stat().st_mtime_ns
                if stamp!=stamps.get(n):
                    try:observe(n,file);stamps[n]=stamp
                    except (PermissionError,json.JSONDecodeError):
                        if rc is not None:raise
            if rc is not None:
                rows=logrows(p/'log.jsonl')
                last=rows[-1] if rows else {}
                success=rc==0 and last.get('status')=='complete' and last.get('sweep')==starts[n]+200000
                success=success and all(r['ok'] for r in rows if r['event']=='audit')
                summary[n]=dict(rc=rc,end=last,complete=success,observations=len(list((p/'metrics').glob('*.json'))))
                write(p/'outcome.json',summary[n]);say(n,summary[n]);del children[n]
        if children:time.sleep(2)
    write(here/'outcomes.json',summary)
def wait():
    q=validate()
    watcher=psutil.Process(prior)
    check(any(Path(v).name=='continue16_frozen.py' for v in watcher.cmdline()),'16k worker identity')
    snapshot=lockdata()
    write(arm,dict(time=now(),pid=os.getpid(),waiting_for=prior,created=watcher.create_time(),jobs=list(starts),hashes=snapshot))
    say('ARMED. Waiting for both final audited 16k checkpoints and worker exit.',prior)
    i=0
    while watcher.is_running():
        check(not stopped(),'hold requested')
        if i%30==0:say('Waiting. Latest 16k checkpoint',max(p.name for p in (six/'measurement').glob('block_*') if (p/'verified.json').is_file()))
        time.sleep(10);i+=1
    check(completed(),'16k ended without a verified completion')
    while lanes()>2:
        check(not stopped(),'hold requested');say('Waiting for two free slots');time.sleep(30)
    check(snapshot==lockdata() and read(arm)['hashes']==snapshot,'locked files changed')
    validate()
    start(q)
def test():
    validate()
    check(not completed(),'unexpected completion')
    t=max(int(p.name[6:]) for p in (six/'measurement').glob('block_*') if (p/'verified.json').is_file())
    check16(t)
    for n in starts:
        m=metrics(n,(dest/n/'start.json').read_bytes())
        check(m['since']==0 and m['N41']==read(manifest)['jobs'][n]['N41'],'metric init')
        say('start metrics OK',n,m['N41'],m['N32'])
    say('16k pair verified through',t,'launch blocked until completion. Active simulation slots',lanes())
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if sys.argv[1:]==['--arm']:
        with (here/'watch.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            wait()
    else:test()
