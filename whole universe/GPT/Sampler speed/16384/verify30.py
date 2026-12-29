from build import here,sha,save,json,sp,os,prev,Path
from run_large import run,decode
from pair import match
from limits import exposure
import sys,math,time
if not __debug__:raise RuntimeError('assertions required')
suite=here/'tests'/'period30'
def seed30(s,engine,seed):
 out=suite/('initial_'+s+'_'+engine+'_'+str(seed))
 f=out/'next.state'
 if not f.exists():
  out.mkdir(parents=True,exist_ok=False)
  exe=here/(engine+'30')/'native.exe'
  assert sha(exe)==json.loads((exe.parent/'manifest.json').read_text())['exe']
  save(out/'angle.dat',(here/'angle.dat').read_bytes())
  with (out/'seed.err').open('xb') as err:
   sp.run([str(exe),'next','=0' if s=='hump' else '=11',str(seed),'1e9','0','16384','1','-'],env={k:v for k,v in os.environ.items() if k not in ['KK','LL','DD']},cwd=out,check=True,stderr=err,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 t,n,m,v=decode(f.read_bytes(),30)
 assert t==0 and len(v)==30 and (m==8196 and min(v)==100 and max(v)>=1396 if s=='hump' else m==14520 and min(v)==max(v)==484)
 return f
def seeds(s,live=False):
 value=(16384300 if live else 730721)+(s=='hump')
 f,g=[seed30(s,e,value) for e in ('fast','ref')]
 x,y=f.read_bytes(),g.read_bytes()
 assert x[:144]+x[152:]==y[:144]+y[152:]
 return f
def test(s,do=False):
 f=seeds(s)
 out={}
 for t,steps in [(0,10),(10,90)]:
  a,b=[suite/(s+str(t)+'_'+e) for e in ['fast','ref']]
  for p,e in [(a,'fast'),(b,'ref')]:
   if do and not (p/'verified.json').exists():run(p,30,steps,source=f,kind=e)
   r=json.loads((p/'verified.json').read_text())
   assert r['start']==t and r['end']==t+steps and r['target']==16384 and r['engine']==e
   assert r['input_hash']==sha(f) and r['exe_hash']==sha(here/(e+'30')/'native.exe')
  match(a,b)
  f=a/'next.state'
  out[str(t)]=dict(sha=sha(f),orders=exposure(a))
 return out
def audit():
 result={s:test(s) for s in ['hump','even']}
 for s in ['hump','even']:result[s+'_seed']=sha(seeds(s,True))
 return result
if __name__=='__main__':
 for s in ['hump','even']:
  print('Checking',s,flush=True)
  test(s,True)
  seeds(s,True)
 save(suite/'pass.json',json.dumps(audit(),indent=1).encode())
 print('30-layer reference checks complete')
