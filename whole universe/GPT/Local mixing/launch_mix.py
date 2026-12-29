from pathlib import Path
import sys,math,subprocess,time
from concurrent.futures import ThreadPoolExecutor
def run(s):
    k=['thin','warm','spread'].index(s)
    name=f'u{t}_{s}_{n}_{rep}'
    cfg=[t,round(math.sqrt(t/40)) if k==2 else 0,78671+t+1991*k+541*rep,n,300 if k==1 else 0,n//2,name,mode]
    a=time.monotonic()
    with open(name+'.csv','x') as f,open(name+'.moves','x') as g:
        subprocess.run(['./run.exe',*map(str,cfg)],stdout=f,stderr=g,check=True)
    print(name,round(time.monotonic()-a,2),flush=True)
if __name__=='__main__':
    t,n,rep,mode=map(int,sys.argv[1:])
    with ThreadPoolExecutor(3) as ex:list(ex.map(run,['thin','warm','spread']))
