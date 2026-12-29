"""Read and verify four active five-channel histories. Run from any directory."""
import sys,json,datetime,hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
def data(f):return json.loads(f.read_bytes())
def rows(f):
    return [json.loads(line) for line in f.read_bytes().splitlines() if line.endswith(b'}')]
one,two=[data(root/f) for f in ['manifest.json','replicas.json']]
work=Path(one['directory'])
assert two['directory']==one['directory'] and one['engine_hash']==two['engine_hash']
now=datetime.datetime.now(datetime.timezone.utc)
print(now.astimezone().isoformat())
for n,orig in one['jobs'].items():
    other=two['jobs'][n+'B']
    assert other['sha256']==orig['sha256']
    assert {k for k in orig['cfg'] if orig['cfg'][k]!=other['cfg'][k]}=={'seed','reseed'}
    samples=[]
    for name,job in ((n,orig),(n+'B',other)):
        d=work/name
        cfg=job['cfg']
        assert data(d/'cfg.json')==cfg and not cfg['gate']
        if '--hash' in sys.argv:
            assert hashlib.sha256((d/'pilot.json').read_bytes()).hexdigest()==job['sha256']
        log=rows(d/'log.jsonl')
        header=log[0]
        assert header['rng']==('seeded' if cfg['reseed'] else 'restored')
        assert header['start_sweep']==800800 and header['target_sweep']==1000800
        assert all(header[k]==v for k,v in cfg['couplings'].items())
        audits=[v for v in log if v['event']=='audit']
        assert all(a['ok'] and a['verify_ok'] and a['foliation_bad_triangles']==a['same_side_tetrahedra']==0 and (not a['links_checked'] or a['link_failures']==0) for a in audits)
        with (d/'profile.jsonl').open('rb') as f:
            first=[json.loads(f.readline()) for _ in range(10)]
            f.seek(max(f.tell(),f.seek(0,2)-4096))
            last=json.loads([s for s in f.read().splitlines() if s.startswith(b'{"sw"') and s.endswith(b'}')][-1])
        samples.append(first)
        assert all(len(v['prof'])==80 and sum(v['prof'])==v['n41'] for v in first+[last])
        elapsed=(now-datetime.datetime.fromisoformat(header['time'].replace('Z','+00:00'))).total_seconds()
        delta=last['sw']-800800
        est=(200000-delta)*elapsed/delta/3600
        metrics=rows(root/(name+'_metrics.jsonl'))
        print(name,'new sweeps',delta,'N41',last['n41'],'audits',len(audits),'latest measured',metrics[-1]['since'],'hours remaining at mean speed',round(est,1),'last event',log[-1]['event'])
        if (d/'stderr.log').stat().st_size:print('Inspect',d/'stderr.log')
    assert all(a['prof']!=b['prof'] and a['sw']==b['sw'] for a,b in zip(*samples))
    print(n,'matched initial geometry, distinct first ten profiles')
