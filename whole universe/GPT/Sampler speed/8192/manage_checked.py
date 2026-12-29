"""Same production queue. Only the sampler implementation changes."""
from production import here,sha,log
from pathlib import Path
import production,run_checked,json
def approved():
 path=here/'tests'/'checked'
 r=json.loads((path/'qualification.json').read_text())
 assert r['runner']==sha(here/'run_checked.py')
 for k in [10,20]:
  d=here/'lab'/('d'+str(k))
  manifest=json.loads((d/'hashes.json').read_text())
  assert r['binaries'][str(k)]==sha(d/'native.exe')==manifest['exe']
  for rel,h in manifest['sources'].items():assert sha(d/rel)==h
  for s in ('hump','even','restart'):
   f=path/(s+str(k)+'_checked')
   v=json.loads((f/'verified.json').read_text())
   assert v['exe_hash']==manifest['exe'] and v['output_hash']==sha(f/'next.state')
  log('qualified',k,manifest['exe'])
 assert production.run is not run_checked.run
 production.run=run_checked.run
if __name__=='__main__':
 approved()
 production.main()
