"""Compare both periods against the independent reference and archived 8192 blocks."""
from pair import case,match
from run import run,here,Path,sha,check,expand,decode
from build import prev,save,OFFSET,OLD,FRAME,size
import time,sys,json,struct,csv
suite=here/'tests'/'validation'
if not __debug__:raise RuntimeError('assertions required')
def previous(k,s,n):
 base=prev/'production'/(s+str(k))
 p=base/('block_%06d.json'%n)
 if not p.is_file():return None
 v=json.loads(p.read_text())
 f=base/v['dir']/'next.state'
 assert v['completed']==n and v['k']==k and v['target']==8192 and v['end']==n+v['offset']
 assert v['output_hash']==sha(f)
 assert len(f.read_bytes())==size(k,OLD)
 assert decode(expand(f.read_bytes(),k),k)[:3:2]==(v['end'],v['pieces'])
 return f
def source(k):
 p=here/'fixtures'/('hump%d.state'%k)
 save(p,previous(k,'hump',3200).read_bytes())
 return p
def lower(k,allow):
 archived=prev/'tests'/'checked'/('hump%d_checked'%k)
 m=json.loads((archived/'verified.json').read_text())
 assert m['output_hash']==sha(archived/'next.state') and m['end']-m['start']==100
 p=suite/('legacy%d'%k)
 if allow and not (p/'verified.json').exists():
  run(p,k,100,source=archived/'input.state',target=8192)
 r=json.loads((p/'verified.json').read_text())
 assert r['input_hash']==sha(archived/'input.state') and r['output_hash']==sha(p/'next.state')
 assert r['exe_hash']==sha(here/('fast%d'%k)/'native.exe')
 check(p,k,m['start'],m['end'],8192)
 a,b=expand((archived/'next.state').read_bytes(),k),(p/'next.state').read_bytes()
 assert a[:144]+a[152:]==b[:144]+b[152:]
 for suffix in ('csv','vol','geom','len','bin'):
  f='next_%07d.'%m['start']+suffix
  assert (archived/f).read_bytes()==(p/f).read_bytes(),f
 print('LEGACY MATCH',k,'layers, 8192 pieces',flush=True)
def audit(k,shape):
 p,q=[suite/(shape+str(k)+'_'+e) for e in ['fast','ref']]
 match(p,q)
 for v,engine in zip((p,q),('fast','ref')):
  r=json.loads((v/'verified.json').read_text())
  assert r['engine']==engine and r['exe_hash']==sha(here/(engine+str(k))/'native.exe')
  assert r['k']==k and r['target']==16384
  assert r['end']-r['start']==dict(hump=100,even=10,restart=90)[shape]
  if shape=='even':assert r['seed']==810361+k and r['start']==0
  if shape=='restart':assert r['input_hash']==sha(suite/('even%d_fast'%k)/'next.state') and r['start']==10
  if shape=='hump':
   assert r['input_hash']==sha(previous(k,'hump',3200))
   raw=(v/'input.state').read_bytes()
   assert raw[:OFFSET+OLD*100]+raw[OFFSET+FRAME*100:]==previous(k,'hump',3200).read_bytes()
 rows=list(csv.reader(next(p.glob('next_*.vol')).read_text().splitlines()))
 peak=max(int(z[4]) for z in rows)
 top=max(int(z[1]) for z in rows)
 assert top>OLD
 if shape=='hump':
  import numpy as np
  sys.path.insert(0,str(prev.parent.parent/'Main continuation'/'Stutter'))
  import stutter
  (sw,a),=list(stutter.frames([next(p.glob('next_*.bin'))]))
  assert sw==r['end'] and len(a)==r['pieces']
  arr=np.frombuffer((p/'next.state').read_bytes(),'<i4',count=25*len(a),offset=OFFSET).reshape(-1,25)
  assert np.array_equal(arr[:,:15],a)
  m,f,share=stutter.one(a,k)
  assert len(m)==k and np.isfinite(f).all() and max(m)==int(rows[-1][4])==np.bincount(a[:,:5].ravel()).max()
  assert share==max(m)/len(a)
 return dict(max_volume=top,peak=peak,end_volume=r['pieces'])
def gate():
 out={}
 for k in (20,10):
  for shape in ['hump','even','restart']:out[shape+str(k)]=audit(k,shape)
  lower(k,False)
 assert sha(here/'angle.dat')==sha(prev/'angle.dat')
 out['hashes']={f:sha(here/f) for f in ['angle.dat','run.py','build.py','pair.py','verify.py','fast10/native.exe','fast20/native.exe','ref10/native.exe','ref20/native.exe']}
 return out
if __name__=='__main__':
 if len(sys.argv)==1:
  for k in (20,10):
   for kind in ['fast','ref']:
    for _ in range(240):
     if (here/(kind+str(k))/'manifest.json').exists():break
     time.sleep(1)
    else:raise RuntimeError('build missing')
   case(suite,k,'hump',100,source(k))
   f=case(suite,k,'even',10)
   case(suite,k,'restart',90,f)
   lower(k,True)
  result=gate()
  save(suite/'pass.json',json.dumps(result,indent=1).encode())
  print('All six 16384 pairs and both archived 8192 replays passed',flush=True)
 elif sys.argv[1:]==['audit']:
  assert gate()==json.loads((suite/'pass.json').read_text())
  print('Verified saved results')
 else:raise SystemExit('use no arguments or audit')
