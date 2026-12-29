"""Production checks, using clean references and ignoring only elapsed time."""
import json,sys,time
from pathlib import Path
from build import here,sha,save
from verify import match
from run_checked import run
from guarded import alter
from production import setup
if not __debug__:raise RuntimeError("assertions required")
original=here/'tests'/'suite_1798384989281650200'
def group(k):
 base=here/'lab'/('d'+str(k))
 out={'exe':sha(base/'native.exe'),'sources':{}}
 for p in (here/('fast'+str(k))).rglob('*'):
  if p.suffix in ['.c','.h']:
   rel=p.relative_to(here/('fast'+str(k)))
   src=base/rel
   assert src.read_bytes()==alter(p.read_text(),p,'d').encode()
   out['sources'][str(rel)]=sha(src)
 save(base/'hashes.json',json.dumps(out,indent=1).encode())
 return out['exe']
def timed(k):
 logs=list(map(json.loads,(here/'lab'/'results.jsonl').read_text().splitlines()))
 r=[]
 for s in ['hump','restart']:
  a,b,c=([z for z in logs if z['length']==100 and int(z['k'])==k and z['shape']==s and z['version']==v][-1] for v in ['fast','d','c'])
  assert b['exe']==group(k)
  assert a['input']==b['input']==c['input']
  for z in [b,c]:
   for p in Path(a['path']).glob('next*'):
    x,y=p.read_bytes(),(Path(z['path'])/p.name).read_bytes()
    if p.suffix=='.state':x=x[:144]+x[152:];y=y[:144]+y[152:]
    assert x==y
  r.append([a,b,c])
 return r
def run_group(path,k):
 times=timed(k)
 for shape in ['hump','even','restart']:
  name=shape+str(k)
  baseline=original/(name+'_ref')
  ref=json.loads((baseline/'verified.json').read_text())
  p=path/(name+'_checked')
  if not (p/'verified.json').exists():
   run(p,k,ref['end']-ref['start'],source=ref['source'] if ref['input_hash'] else None,seed=ref['seed'] or 123)
  match(p,baseline)
  assert json.loads((p/'verified.json').read_text())['exe_hash']==group(k)
 return times
if __name__=='__main__':
 path=here/'tests'/'checked'
 times=[]
 for k in map(int,sys.argv[1:] or [20,10]):
  times.extend(run_group(path,k))
 if not sys.argv[1:]:
  cpu=[sum(v['cpu'] for v in t) for t in zip(*times)]
  assert cpu[1]<cpu[0] and all(t[1]['cpu']<t[0]['cpu'] for t in times)
  save(path/'qualification.json',json.dumps(dict(cpu=cpu,times=times,binaries={k:group(k) for k in [10,20]},runner=sha(here/'run_checked.py')),indent=1).encode())
  print('CPU totals, fast/checked/experimental',cpu)
