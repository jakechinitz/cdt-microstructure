"""Validate chosen engine against locked references, then publish a read-only release manifest."""
import json,sys,os
from build import here,sha,save
from run_large import run
from pair import match
from test_results import stats
from verify import suite,gate
import verify30 as v30
from limits import exposure
from queue_large import policy,lanes,setup
if not __debug__:raise RuntimeError('assertions required')
def confirm(k,kind,do):
 assert kind in ('fast','wide')
 if kind=='fast':return {}
 table,options=stats(k)
 assert kind in options
 inputs=['hump20','even20','restart20'] if k==20 else ['hump0','hump10','even0','even10']
 out={}
 for name in inputs:
  f=(suite if k==20 else v30.suite)/(name+'_ref')
  t=json.loads((f/'verified.json').read_text())
  p=here/'tests'/(kind+str(k))/name
  if do and not (p/'verified.json').exists():
   run(p,k,t['end']-t['start'],source=t['source'] if t['input_hash'] else None,seed=t['seed'] or 123,kind=kind)
  match(p,f)
  r=json.loads((p/'verified.json').read_text())
  assert r['exe_hash']==sha(here/(kind+str(k))/'native.exe')
  out[name]=dict(hash=r['output_hash'],order=exposure(p))
 return out
def release(versions):
 assert set(versions)=={'20','30'} and set(lanes)=={(k,s) for k in [20,30] for s in ['even','hump']}
 assert gate()==json.loads((suite/'pass.json').read_text())
 assert v30.audit()==json.loads((v30.suite/'pass.json').read_text())
 evidence={}
 hashes={}
 for k in (20,30):
  v=versions[str(k)]
  evidence[str(k)]=confirm(k,v,False)
  for s in ['even','hump']:
   f,_,_=setup(k,s)
   if f: hashes[os.path.relpath(f,here)]=sha(f)
  for ext in ['native.exe','manifest.json']:
   rel=v+str(k)+'/'+ext
   hashes[rel]=sha(here/rel)
 for name in ['run_large.py','queue_large.py','verify30.py','limits.py','angle.dat','tests/period30/pass.json','tests/validation/pass.json']:
  hashes[name]=sha(here/name)
 data=dict(engines=versions,proof=evidence,hashes=hashes)
 temp=here/'large_release.pending'
 save(temp,json.dumps(data,indent=1).encode())
 assert not policy.exists()
 temp.rename(policy)
 print('Released',versions,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='confirm':confirm(int(sys.argv[2]),'wide',True)
 elif sys.argv[1]=='release':release({'20':sys.argv[2],'30':sys.argv[3]})
 else:raise SystemExit('confirm 20/30 or release <20 build> <30 build>')
