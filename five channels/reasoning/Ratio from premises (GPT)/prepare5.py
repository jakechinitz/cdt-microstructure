"""Offline only. Read H witnesses and write isolated templates. Never execute H."""
from r5_dictionary import *
import hashlib,sys
from collections import Counter
from itertools import combinations
base=Path('C:/cdt_phase_test')
H=base/'large_volume_2026-12-08'
dest=home/'r5_staged'
dest.mkdir(exist_ok=True)
sys.path.insert(0,str(H/'tools'))
import measure
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest={}
for fname in ('MANIFEST.sha256','AMENDMENT_1.sha256'):
 for s in (H/fname).read_text().splitlines():
    if s.strip():
        h,n=s.split(None,1);manifest[n.strip()]=h
assert sha(base/'cdt4z.exe')==manifest['ENGINE']
assert sha(H/'tools'/'measure.py')==manifest['tools/measure.py']
def inspect(a):
    name=f'inputs/{a}_sweep800000.json'
    p=H/name
    assert sha(p)==manifest[name]
    b=json.loads(p.read_text())
    m=measure.full(b)
    assert b['K']==80 and m['sweep']==800000 and abs(m['N41']-64000)<640
    vt={int(u):t for u,t in b['vtime'].items()}
    tetra=[Counter() for i in range(80)]
    for s in b['pent'].values():
        t=Counter(vt[v] for v in s)
        f,g=t.keys()
        assert (g-f)%80 in (1,79)
        j,h=t.most_common(1)[0]
        if h==4:tetra[j][tuple(sorted(i for i in s if vt[i]==j))]+=1
    assert 2*sum(map(len,tetra))==m['N41']
    for c in tetra:
        assert set(c.values())=={2}
        tri=Counter(x for s in c for x in combinations(s,3))
        assert set(tri.values())=={2}
        # mod-two b1 by binary elimination of the triangle boundaries
        edges={e:i for i,e in enumerate(sorted(set(e for f in tri for e in combinations(f,2))))}
        vertices=set(i for e in edges for i in e);L={}
        for f in tri:
            z=sum(1<<edges[e] for e in combinations(f,2))
            while z:
                k=z.bit_length()
                if k not in L:L[k]=z;break
                z^=L[k]
        assert len(edges)-len(vertices)+1-len(L)==0
    return p,{k:m[k] for k in ('sweep','N41','N32','N4','N0','q','f')},sha(p)
z=calc(5);k4=float(mp.mpf('.923')+(z['k0']-calc(3)['k0'])/6)
result={}
for i,a in enumerate(('C40','C15')):
    p,m,h=inspect(a);print(a,m,flush=True)
    result[a]=dict(stats=m,sha256=h)
    # Templates need a fresh output directory. Pilot only, no production command.
    cfg=dict(couplings=dict(eps=.001,k0=float(z['k0']),Delta=float(z['Delta']),k4=k4,target_N41=64000),
             input=str(p),output='state.json',seed=59121+i,to_sweep=800800,gate=False,
             profile_log='profile.jsonl',k4_log='k4.csv',stats_json='stats.json',log='log.jsonl',stop_file='STOP',
             stage=4,reseed=True,resume_if_exists=False,audit_every=200,links_every=800,
             born_audit_every=0,checkpoint_every=200,emulate_python_82=False,feedback=True,segment=40,gain=.5)
    put(dest/(a+'.pilot.template.json'),json.dumps(cfg,indent=1))
assert result['C15']['stats']['q']>result['C40']['stats']['q']
put(dest/'seeds.json',json.dumps(dict(engine=manifest['ENGINE'],source=sha(base/'engine_z/born.cpp'),starts=result),indent=1))
