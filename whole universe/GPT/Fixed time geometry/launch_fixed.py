from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,subprocess,time,math
names=['thin','warm','spread']
ts=[512,1024,2048]
def run(cfg):
    t,k,n,rep=cfg
    p=round(math.sqrt(t/40)) if k==2 else 0
    name=f'u{t}_{names[k]}_{n}_{rep}'
    cmd=[str(Path('monitor.exe').resolve()),str(t),str(p),str(78671+t+1991*k+541*rep),str(n),str(300 if k==1 else 0),str(n//2),name]
    st=time.monotonic()
    with open(name+'.csv','x') as out:subprocess.run(cmd,stdout=out,check=True)
    print(name,round(time.monotonic()-st,1),flush=True)
if __name__=='__main__':
    n,rep=map(int,sys.argv[1:3])
    with ThreadPoolExecutor(3) as ex:list(ex.map(run,[(t,k,n,rep) for t in (list(map(int,sys.argv[3:])) or ts) for k in range(3)]))
