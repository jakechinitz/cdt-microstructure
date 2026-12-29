from pathlib import Path
import time,sys,subprocess
from concurrent.futures import ThreadPoolExecutor
def run(cfg):
    pilot,t,k,nb=cfg;s=['thin','spread'][k]
    stem=f'pilot{nb}_{s}' if pilot else f'u{t}_{s}'
    p=-1 if pilot else (round((t/40)**.5) if k else 0)
    rng=(523010+501*k+221*nb if pilot else 734741+17*t+107*k)
    initial=f'../Local mixing/u512_{s}_16000_{k}_16000' if pilot else 'none'
    cmd=['./timed.exe',t,p,rng,18 if pilot else 60,nb,5 if pilot else 10,stem,int(not pilot),initial]
    a=time.perf_counter()
    with open(stem+'.csv','x') as out,open(stem+'.times','x') as times:
        subprocess.run(list(map(str,cmd)),stdout=out,stderr=times,check=True)
    print(stem,round(time.perf_counter()-a,2),Path(stem+'.times').read_text().splitlines()[-1],flush=True)
if __name__=='__main__':
    pilot=sys.argv[1]=='pilot'
    if pilot:tasks=[(True,512,k,b) for b in (3,1,12,6) for k in range(2)]
    else:
        nb=int(Path('slots.txt').read_text())
        tasks=[(False,t,k,nb) for k in range(2) for t in [512,1024,2048]]
    with ThreadPoolExecutor(2 if pilot else 3) as ex:list(ex.map(run,tasks))
