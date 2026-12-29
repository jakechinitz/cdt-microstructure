"""Checkpointed recovery -> two short H pilots -> recovery-gated 16k production."""
import recover as r
from recover import q,home,sha,save,Path,json,sys,os,msvcrt,ThreadPoolExecutor
import subprocess as sp,math,csv,time
stage=q.here.parents[1]/'Ratio from premises'/'r5_staged'
root=home/'pilot5'
engine=Path('C:/cdt_phase_test/cdt4z.exe')
names=('C40','C15')
pilot_stop=root/'PAUSE'
def cfg(a):return stage/(a+'.pilot.template.json')
def seal():
 meta=json.loads((stage/'seeds.json').read_text())
 assert sha(engine)==meta['engine']
 files=[Path(__file__),home/'recover.py',home/'sealed.json',stage/'seeds.json',stage.parent/'r5_numbers.json']
 for i,a in enumerate(names):
    c=json.loads(cfg(a).read_text())
    assert c['couplings']==dict(eps=.001,k0=3.4215623928143537,Delta=.5849849021308499,k4=1.126251546276258,target_N41=64000)
    assert not c['gate'] and c['reseed'] and not c['resume_if_exists'] and c['feedback']
    assert c['seed']==59121+i and c['to_sweep']==800800 and c['segment']==40 and c['gain']==.5
    assert c['checkpoint_every']==c['audit_every']==200 and c['links_every']==800
    assert c['output']=='state.json' and c['stop_file']=='STOP'
    p=Path(c['input']);assert p.is_absolute() and sha(p)==meta['starts'][a]['sha256']
    files.append(cfg(a))
 return dict(engine=str(engine),sha256=meta['engine'],hashes={str(p):sha(p) for p in files},
             order=[list(r.seeds),list(names),[s+str(k) for k,s in q.lanes]],additional_sweeps=[100000,800,100000],
             min_freed_for_16k=2)
def verify_inputs():
 assert json.loads((root/'queue.json').read_text())==seal()
def validate(a,d):
 c=json.loads(cfg(a).read_text())
 assert (d/'cfg.json').read_bytes()==cfg(a).read_bytes()
 log=[json.loads(v) for v in (d/'log.jsonl').read_text().splitlines()]
 x=log[0];z=log[-1]
 assert x['event']=='start' and x['start_sweep']==800000 and x['target_sweep']==800800 and x['rng']=='seeded'
 assert all(x[k]==v for k,v in c['couplings'].items())
 assert z['event']=='end' and z['status']=='complete' and z['sweep']==800800
 audits=[v for v in log if v['event']=='audit']
 assert [v['sweep'] for v in audits]==[800200,800400,800600,800800]
 assert all(v['ok'] and v['verify_ok'] and not v['foliation_bad_triangles'] and not v['same_side_tetrahedra'] for v in audits)
 assert audits[-1]['links_checked'] and not audits[-1]['link_failures']
 pr=[json.loads(v) for v in (d/'profile.jsonl').read_text().splitlines()]
 assert [v['sw'] for v in pr]==list(range(800001,800801))
 assert all(len(v['prof'])==80 and min(v['prof'])>0 and sum(v['prof'])==v['n41'] for v in pr)
 assert all(pr[-1][k.lower()]==z[k] for k in ('N41','N32','N0'))
 with (d/'k4.csv').open() as f:feed=list(csv.reader(f))[1:]
 assert [int(v[0]) for v in feed]==list(range(800040,800801,40)) and all(math.isfinite(float(v[1])) for v in feed)
 b=json.loads((d/'state.json').read_text())
 assert b['meta']['sweep']==800800 and b['K']==80 and len(b['pent'])==z['N4'] and len(b['vtime'])==z['N0']
 assert not json.loads((d/'stats.json').read_text())['gate']
 return dict(name=a,folder=d.name,seconds=z['seconds'],end=z['sweep'],N41=z['N41'],N32=z['N32'],N0=z['N0'],
      final_k4=z['final_k4'],peak_order=pr[-1]['maxdeg'],distinct_profiles=len({tuple(v['prof']) for v in pr}),
      max_pin_error=max(abs(v['n41']-64000) for v in pr),state_sha256=sha(d/'state.json'),audits=len(audits))
def pilot(a):
 result=root/(a+'.json')
 if result.is_file():
    v=json.loads(result.read_text());assert validate(a,root/v['folder'])==v
    return v
 assert not r.paused() and not pilot_stop.exists()
 d=root/(a+'_'+str(time.time_ns()));d.mkdir()
 save(d/'cfg.json',cfg(a).read_bytes())
 q.log('pilot',a,d.name,'800 new sweeps')
 with (d/'console.log').open('xb') as stdout,(d/'driver.err').open('xb') as stderr:
    sp.run([str(engine),'born','cfg.json'],cwd=d,stdout=stdout,stderr=stderr,stdin=sp.DEVNULL,
       creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,check=True)
 v=validate(a,d);save(result,json.dumps(v,indent=1).encode());q.log('pilot verified',v)
 return v
def decision(complete,verified,n):
 if not complete:return 'recovery'
 if not verified:return 'pilot'
 return '16k' if n>=2 else 'hold'
def main():
 with (q.root/'controller.lock').open('a+b') as f:
    f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
    assert (r.replay/'PAUSE').exists() and not r.paused() and not pilot_stop.exists()
    assert not any(q.root.glob('*/block_*.json'))
    verify_inputs();r.prepare();q.preflight();assert q.ready()
    assert (home/'baseline.json').exists()
    q.log('R5 controller',os.getpid(),'recovery then two pilots then gated 16k')
    with ThreadPoolExecutor(4) as pool:ok=list(pool.map(r.lane,r.seeds))
    if not all(ok) or r.paused() or pilot_stop.exists():return q.log('recovery paused')
    assert all(r.restore(a)[1]==200000 for a in r.seeds)
    verify_inputs();r.prepare()
    passed=r.evaluate()
    if r.paused() or pilot_stop.exists():return q.log('paused before pilots')
    q.log('recovery verdict',passed,'pilots independent of this verdict')
    with ThreadPoolExecutor(2) as pool:results=list(pool.map(pilot,names))
    assert len(results)==2 and all(s['end']==800800 for s in results)
    verify_inputs()
    verdict=json.loads((home/'verdict.json').read_text())
    n=sum(bool(verdict['results'][a]['recovered']) for a in ('free1','free2','free3'))
    assert passed==(n>=2)==verdict['release']
    state=decision(True,True,n)
    save(root/'finished.json',json.dumps(dict(pilots=results,next=state),indent=1).encode())
    if state=='hold':return q.log('both pilots finished, recovery gate holds 16k')
    q.preflight()
    if r.paused() or pilot_stop.exists():return q.log('paused before 16k')
    r.hold.rename(home/'passed_production_hold.txt')
    q.log('both pilots verified and recovery passed, releasing 16k')
 if not q.paused():q.main()
if __name__=='__main__':
 if sys.argv[1:]==['start']:main()
 elif sys.argv[1:]==['seal']:
    assert r.hold.read_bytes()==r.mark
    r.prepare();save(root/'queue.json',json.dumps(seal(),indent=1).encode());verify_inputs()
    print('verified',seal()['order'])
 elif sys.argv[1:]==['status']:
    verify_inputs()
    print('recovery',[(a,len(r.records(a))*800) for a in r.seeds])
    print('pilot 5',[(a,(root/(a+'.json')).exists()) for a in names],'16k held',r.hold.exists())
    print('pilot directories',[p.name for p in root.iterdir() if p.is_dir()])
    q.status()
 else:raise SystemExit('use seal, start or status')
