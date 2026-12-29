import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import time,subprocess
def src(t,s):
 return Path('../Corrected universe screen')/f'n{t}_{s}_b1.txt'
def run(args):
 t,s,sw,mode,seed=args
 n=f'p{t}_{s}_{sw}_{mode}_{seed}'
 a=time.monotonic()
 with open(n+'.csv','x') as f:
  subprocess.run([str(Path('run_local.exe').resolve()),str(t),str(s),str(seed+s*731),str(sw),str(mode),n,str(src(t,s))],stdout=f,check=True)
 print(n,round(time.monotonic()-a,2),flush=True)
if __name__=='__main__':
 t,sw,seed=map(int,sys.argv[1:4])
 with ThreadPoolExecutor(3) as ex:list(ex.map(run,[(t,s,sw,m,seed) for m in (1,0) for s in (0,3,6)]))
