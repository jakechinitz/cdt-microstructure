"""Release gate. Legacy limits and expanded limits are separate tests."""
from whole_verify import here,suite,save,sha,read,valid,compare,pair,replay,exposure,json,sys,Path
from whole_build import full
from whole_control import control
import time
cases=[(20,'hump20'),(30,'hump0'),(30,'hump10')]
low=[(20,'even20'),(20,'restart20'),(30,'even0'),(30,'even10')]
def archive(k,n,kind,do):
 old=here/'tests'/('wide'+str(k))/n
 r=valid(old)
 name=n+'_'+str(k)
 p=suite/(name if kind=='whole' else name+'_'+kind)
 if do and not (p/'verified.json').exists():
  from control_replay import run
  run(p,k,r['end']-r['start'],source=Path(r['source']),kind=kind)
 z=valid(p)
 for fld in ['k','start','end','input_hash','target']:assert r[fld]==z[fld]
 assert z['engine']==kind
 if kind=='guarded':compare(old,p)
 return p
def tree(folder):
 manifest=json.loads((folder/'manifest.json').read_text())
 assert sha(folder/'native.exe')==manifest['exe']
 for f,(_,h) in manifest['files'].items():assert sha(folder/f)==h
 return manifest
def source_gate():
 for k in [10,20,30]:
  for kind in (['whole','simple'] if k==10 else ['whole','simple','guarded']):
   folder=here/(kind+str(k))
   src=here/(('ref' if kind=='simple' else 'fast' if k==10 else 'wide')+str(k))
   a=tree(folder);b=tree(src)
   assert a['source']==src.name and set(a['files'])==set(b['files'])
   for f in a['files']:
    change=control if kind=='guarded' else full
    assert change(Path(f).name,(src/f).read_text()).encode()==(folder/f).read_bytes()
    if Path(f).name not in ('longk.c','scan_kernel.h'):assert (src/f).read_text()==(folder/f).read_text()
def audit():
 source_gate()
 out={}
 for k,n in low:out[n]=replay(k,n,False)
 for k,n in cases:
  a,b,c=[archive(k,n,h,False) for h in ('guarded','whole','simple')]
  old=here/'tests'/('wide'+str(k))/n
  out[n]=dict(guarded=compare(old,a),expanded=compare(b,c),old_peak=exposure(a)['max_peak'],
       new_peak=exposure(b)['max_peak'],different_volumes=next(a.glob('*.vol')).read_bytes()!=next(b.glob('*.vol')).read_bytes())
 for k in (20,30):
  for s in ('even','stutter'):out[s+'Seed'+str(k)]=pair(k,s,False)
 out['actual_high']=pair(10,'high',False)
 for k in [10,20]:
  log=suite/('probe'+str(k))/'probe.log'
  assert 'commit and forced rollback match' in log.read_text()
  out['probe'+str(k)]=sha(log)
 return out
if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='audit':save(suite/'qualified.json',json.dumps(audit(),indent=1).encode())
 elif mode=='controls':
  for k,n in low:replay(k,n,True)
  for k,n in cases:archive(k,n,'guarded',True)
 elif mode=='expanded':
  for k,n in cases:archive(k,n,'whole',True)
 elif mode=='reference':
  for k,n in cases:archive(k,n,'simple',True)
 else:raise ValueError(mode)
