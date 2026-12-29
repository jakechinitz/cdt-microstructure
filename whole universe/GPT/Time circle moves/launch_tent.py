from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,subprocess,time
def run(t,s,sw,r):
 n=f'v{t}_{s}_{sw}_r{r}'
 cmd=[str(Path('run.exe').resolve()),str(t),str(s),str(t*307+s*251+7721),str(sw),str(r),n]
 with open(n+'.csv','x') as f:
  a=time.monotonic()
  subprocess.run(cmd,check=True,stdout=f)
  print(n,time.monotonic()-a,flush=True)
if __name__=='__main__':
 t,sw,r=map(int,sys.argv[1:4])
 with ThreadPoolExecutor(3) as ex:list(ex.map(lambda s:run(t,s,sw,r),[0,3,6]))
