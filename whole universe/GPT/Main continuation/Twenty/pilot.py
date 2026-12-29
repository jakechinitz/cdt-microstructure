import subprocess as sp,time,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
for k in ('KK','LL','DD'):os.environ.pop(k,None)
def run(n):
 start='seeds/'+n+'.state'
 for b in (100,200):
  stem='pilot/'+n+'_'+str(b)
  print(n,b,time.ctime(),flush=True)
  assert not Path(stem+'.state').exists()
  sp.run([str(Path('twenty.exe').resolve()),stem,'=7','812121','1e9',str(b),'4096','1',start],check=True,creationflags=sp.CREATE_NO_WINDOW|sp.IDLE_PRIORITY_CLASS)
  start=stem+'.state'
 print(n,'done',time.ctime(),flush=True)
Path('pilot').mkdir(exist_ok=True)
with ThreadPoolExecutor(2) as pool:list(pool.map(run,['even4096','hump4096']))
