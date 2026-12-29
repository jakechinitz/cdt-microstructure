"""Audit accelerated handoff and compare timings against recent original blocks."""
from pathlib import Path
import json,hashlib
from statistics import median
for k,d in [(10,Path('.')),(20,Path('Twenty'))]:
 exe=d/f'native_fast{k}.exe'
 engine=hashlib.sha256(exe.read_bytes()).hexdigest()
 for n in ('even4096','hump4096'):
  z=[json.loads(p.read_text()) for p in sorted((d/'verified').glob(n+'_*.json'))]
  old=[r for r in z if 'engine' not in r]
  new=z[len(old):]
  if not new:
   print(k,n,'awaiting first block');continue
  assert all(r['engine_sha256']==engine for r in new)
  for a,b in zip([old[-1]]+new,new):
   assert a['sweep']==b['begin'] and a['state']==b['source'] and a['sha256']==b['source_sha256']
  for r in [old[-1],new[0],new[-1]]:
   assert hashlib.sha256((d/r['state']).read_bytes()).hexdigest()==r['sha256']
  ref=old[-1]['seconds'];t=new[0]['seconds']
  dt=median(r['seconds']/(r['sweep']-r['begin']) for r in new[-8:])
  print(k,n,'handoff',old[-1]['completed'],'current',z[-1]['completed'],'old %.1fs fast %.1fs ratio %.2f recent %.4fs/sweep to 100k %.0f min'%(ref,t,ref/t,dt,(100000-z[-1]['completed'])*dt/60))
