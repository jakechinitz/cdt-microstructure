"""Audit the two archived geometries without starting any Monte Carlo steps."""
from pathlib import Path
import collections,hashlib,sys,json,subprocess as sp,shutil,datetime
here=Path(__file__).resolve().parent
root=Path('C:/cdt_phase_test')
large=root/'large_volume_2026-12-08'
vm=root/'alpha7_vm'
stage=here.parents[1]/'Ratio from premises'/'r5_staged'
rules=here.parents[2]/'Free webs 2026-12-26'/'Five channels'
dest=root/'r5_registered32k_2026-12-29'
exe=root/'cdt4z.exe'
six=root/'ordinary5_Fresh16kFrozen01'
flags=sp.CREATE_NO_WINDOW|sp.IDLE_PRIORITY_CLASS
starts={'A4':470000,'A6':300000}
def check(ok,why):
    if not ok:raise RuntimeError(why)
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):
    with p.open('x') as f:json.dump(x,f,indent=2,allow_nan=False)
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def say(*a):print(now(),*a,flush=True)
def logrows(p):
    with p.open() as f:
        return [json.loads(l) for l in f if l.endswith('\n') and l.strip()]
def verified(rootdir,manifest,p):
    tag=p.relative_to(rootdir).as_posix()
    h=sha(p)
    check(any(line.strip().endswith(tag) and line.split()[0]==h for line in manifest.read_text().splitlines()),tag)
    return h
def cnt(s):return collections.Counter(x for a in s['pent'].values() for x in a)
def audit(p):
    m=json.loads(sp.check_output([str(exe),'audit',str(p),'--links'],creationflags=flags))
    check(m['verify_ok'] and m['links_checked'] and m['link_failures']==m['foliation_slice_defects']==m['euler_char']==0,str(p))
    return m
def build():
    check(not dest.exists(),'output exists')
    hashes={}
    for name in ['RULE_R5','RULE_R5_ADDENDUM_1']:
        p=rules/(name+'.txt')
        check(sha(p)==(rules/(name+'.sha256')).read_text().split()[0],name)
        hashes[str(p)]=sha(p)
    check(sha(exe)==read(stage/'seeds.json')['engine']==read(here.parent/'manifest.json')['engine_hash'],'engine mismatch')
    hashes[str(exe)]=sha(exe)
    hashes[str(large/'tools/measure.py')]=verified(large,large/'MANIFEST.sha256',large/'tools/measure.py')
    b1=root/'starts/blob_8k_k80.json';n3=root/'starts/N3_s170k.json'
    for name,inp,at in [('N3',b1,0),('A4',n3,170000),('A6',b1,0)]:
        home=root/'native' if name=='N3' else vm
        d=home/'runs'/name
        for p in (d/'cfg.json',inp):
            hashes[str(p)]=verified(root,home/('HASHES_'+home.name+'.sha256'),p)
        cfg=read(d/'cfg.json');log=logrows(d/'log.jsonl')
        check((d/cfg['input']).resolve()==inp.resolve() and (d/log[0]['input']).resolve()==inp.resolve() and log[0]['start_sweep']==at,'input provenance')
        target=starts.get(name,170000)
        check(any(r.get('event')=='audit' and r.get('sweep')==target and r.get('ok') for r in log),'source audit')
    check('byte copy of native/runs/N3/state.json at meta.sweep 170000' in (root/'RUN_NOTES.md').read_text(encoding='utf-8',errors='replace'),'N3 provenance')
    parent=cnt(read(b1));branch=cnt(read(n3))
    jobs={};counts={}
    for i,(name,sweep) in enumerate(starts.items()):
        original=large/'inputs'/f'{name}_sweep{sweep}.json'
        h=verified(large,large/'MANIFEST.sha256',original)
        check(h==sha(vm/'runs'/name/'state.json'),'archived endpoint differs')
        s=read(original);v=cnt(s);counts[name]=v
        check(s['K']==80 and s['meta']['sweep']==sweep and len(v)==len(s['vtime']),'geometry identity')
        c=logrows(vm/'runs'/name/'log.jsonl')[-1]
        check(c['status']=='complete' and c['sweep']==sweep and c['N4']==len(s['pent']),'archive completion')
        metrics=audit(original)
        cfg=read(stage/(('C40','C15')[i]+'.pilot.template.json'))
        check(cfg['couplings']==dict(k0=3.4215623928143537,Delta=.5849849021308499,eps=.001,k4=1.126251546276258,target_N41=64000),'template')
        cfg['couplings']['target_N41']=32000
        cfg.update(input='start.json',seed=59341+i,to_sweep=sweep+200000)
        ref=read(root/'r5_200k_2026-12-27'/('C40','C15')[i]/'cfg.json')
        check(all(v==ref[k] for k,v in cfg.items() if k not in ('input','to_sweep','couplings','seed','reseed','resume_if_exists')),'H options')
        check(cfg['reseed'] and not cfg['resume_if_exists'] and not cfg['gate'] and cfg['feedback'] and cfg['segment']==40 and cfg['gain']==.5,'sampler')
        jobs[name]=dict(start=str(original),sha256=h,base=sweep,cfg=cfg,audit=metrics,N41=c['N41'],N32=c['N32'],N0=c['N0'],
                        previous_seed=read(vm/'runs'/name/'cfg.json')['seed'],top10=v.most_common(10),from_B1=len(parent.keys()&v.keys()),top10_from_B1=len(parent.keys()&dict(v.most_common(10)).keys()))
    old=parent.keys()&branch.keys()&counts['A4'].keys()&counts['A6'].keys()
    check(len(old)==10,'shared ID evidence')
    shared={k:[q[k] for q in (parent,branch,counts['A4'],counts['A6'])] for k in sorted(old)}
    out=dict(time=now(),source_hashes=hashes,output=str(dest),jobs=jobs,ancestry=dict(routes=['B1 -> N3 at 170000 -> A4','B1 -> A6'],common_vertex_orders_B1_N3_A4_A6=shared,independent_geometry_origins=False))
    for name,j in jobs.items():say(name,'verified',j['N41'],j['N32'],j['top10'][0],j['from_B1'])
    say('shared B1 vertex count',len(old))
    return out
if __name__=='__main__':
    obj=build()
    if sys.argv[1:]==['--stage']:
        dest.mkdir()
        for name,j in obj['jobs'].items():
            d=dest/name;d.mkdir();(d/'metrics').mkdir();(d/'archive').mkdir()
            shutil.copyfile(j['start'],d/'start.json')
            check(sha(d/'start.json')==j['sha256'],'copy')
            write(d/'cfg.json',j['cfg'])
        write(here/'staged.json',obj)
        say('staged only',dest)
