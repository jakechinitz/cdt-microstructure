"""Read geometry at each rolling checkpoint without affecting either chain."""
import sys,json,time,hashlib,datetime,traceback,msvcrt
from pathlib import Path
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
manifest=json.loads((here/'manifest.json').read_bytes())
work=Path(manifest['directory'])
sys.path.insert(0,str(work.parent/'large_volume_2026-12-08'/'tools'))
import measure
sys.path.insert(0,str(work.parent/'anchor_128k_2026-12-17'/'tools'))
import read_71_a4_revised as rev
base=800800
last=base+200000
def sample(n,p):
    raw=p.read_bytes()
    s=json.loads(raw)
    sw=s['meta']['sweep']
    assert s['K']==80 and base<=sw<=last
    dest=work/n/'metrics'/f'{sw}.json'
    if dest.exists():return sw
    m=measure.full(s)
    assert m['N4']==m['N41']+m['N32'] and m['N0']==len(s['vtime'])
    m.update(since=sw-base,sha256=hashlib.sha256(raw).hexdigest(),k4=s['extra']['born_k4'])
    try:m['amplitude']=rev.amplitude(m)
    except ValueError:m['amplitude']=None
    if sw>base and (sw-base)%10000==0:
        arc=work/n/'archive'/f'{sw}.json'
        if not arc.exists():
            with arc.open('xb') as f:f.write(raw)
        assert hashlib.sha256(arc.read_bytes()).hexdigest()==m['sha256']
    with dest.open('x') as f:json.dump(m,f)
    with (here/(n+'_metrics.jsonl')).open('a') as f:
        f.write(json.dumps({k:m[k] for k in ('since','sweep','N0','N41','N32','N4','q','f','amplitude','k4','sha256','O','nv')})+'\n')
    print(datetime.datetime.now().isoformat(),n,sw,m['q'],m['amplitude'],flush=True)
    return sw
def main():
    stamps={}
    pending=set(manifest['jobs'])
    for n in sorted(pending):
        for sub in ['metrics','archive']:(work/n/sub).mkdir(exist_ok=True)
        sample(n,work/n/'pilot.json')
    while pending:
        for n in sorted(pending):
            p=work/n/'state.json'
            try:
                if not p.exists():continue
                t=p.stat().st_mtime_ns
                if stamps.get(n)==t:continue
                sw=sample(n,p)
                stamps[n]=t
                if sw==last:pending.remove(n)
            except Exception:traceback.print_exc()
        if pending:time.sleep(6)
    print('Both endpoint measurements saved.',flush=True)
if __name__=='__main__':
    with (work/'observer.lock').open('a+b') as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        main()
