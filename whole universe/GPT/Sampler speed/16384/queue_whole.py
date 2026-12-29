"""Active queue. Same 4 lanes, starts, budget, action and sampler, full patch storage."""
import sys,json
import queue_large as q
from whole_run import run
from whole_final import audit,source_gate,suite as replay_suite
from build import save,FRAME
manifest=q.here/'whole_release.json'
seeds=q.here/'stress_starts'/'seeds.json'
digest='a862da2c71a6347d4f3ea1e7f562d2d3d8bec0ccec6bcbc0b7e55fdd84da10a5'
original_preflight=q.preflight
lanes=q.lanes=[(k,s) for k in (20,30) for s in ('even','stutter')]
def setup(k,s):
 assert (k,s) in lanes and q.sha(seeds)==digest
 name=s+str(k)
 spec=json.loads(seeds.read_text())[name]
 path=seeds.parent/name/'wide.state'
 assert q.sha(path)==spec['sha'] and q.engine(k)=='whole'
 t,n,m,b=q.decode(path.read_bytes(),k)
 assert t==0 and m==spec['pieces'] and n==spec['points'] and list(b)==spec['volumes']
 return path,spec['seed'],q.root/name
def release():
 assert (replay_suite/'inverse88800'/'pass.txt').read_text().strip()=='passed'
 arrows=replay_suite/'arrows'
 assert len(json.loads((arrows/'comparison.json').read_text()))==6
 for start in [88800,800,24000,48000,64800,80800]:
  assert (arrows/f'whole{start}.log').read_bytes()==(arrows/f'simple{start}.log').read_bytes()
 assert audit()==json.loads((replay_suite/'qualified.json').read_text())
 assert FRAME==24576 and q.budget==100000 and q.batch==800
 files=['whole_run.py','whole_replay.py','whole_build.py','whole_verify.py','whole_control.py',
        'control_replay.py','whole_final.py','whole_probe.h','whole_probe.py','whole_inverse.h','whole_inverse.py',
        'queue_whole.py','queue_large.py','whole_release_inputs.txt','limits.py','large_release.json','angle.dat',
        'tests/whole/qualified.json','tests/whole/inverse88800/inverse.log',
        'tests/whole/inverse88800/pass.txt','stress_starts/seeds.json']
 files+=['whole_arrow_audit.py','tests/whole/arrows/comparison.json']
 files.extend(p.relative_to(q.here).as_posix() for p in sorted(arrows.glob('*.log')))
 for k in (10,20,30):
  for e in (['whole','simple'] if k==10 else ['whole','simple','guarded']):
   files.extend(e+str(k)+'/'+f for f in ('manifest.json','native.exe'))
 for k,s in lanes:
  path,seed,base=setup(k,s)
  files.append(path.relative_to(q.here).as_posix())
 assert len(set(lanes))==len(lanes)==4
 assert not any(p for p in q.root.glob('*/block_*.json') if p.parent.name not in {s+str(k) for k,s in lanes})
 hashes={p:q.sha(q.here/p) for p in files}
 return dict(hashes=hashes,capacity=FRAME,budget=q.budget,lanes=[list(t) for t in lanes])
def preflight():
 assert manifest.exists() and json.loads(manifest.read_text())==release()
 original_preflight()
 q.log('Qualified full local capacity',FRAME,'old threshold monitored only',lanes)
q.setup=setup
q.engine=lambda k:'whole'
q.run=run
q.preflight=preflight
restore,base_main,status=q.restore,q.base_main,q.status
if __name__=='__main__':
 if sys.argv[1:]==['start']:q.main()
 elif sys.argv[1:]==['status']:status()
 elif sys.argv[1:]==['check']:preflight();status()
 elif sys.argv[1:]==['seal']:
  assert (q.here/'PAUSE').exists() and not any(q.root.glob('*/block_*.json'))
  original_preflight()
  save(manifest,json.dumps(release(),indent=1).encode())
 else:raise SystemExit('use status, check, seal or start')
