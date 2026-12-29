import subprocess,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def run(lk):
    l,k=lk;stem='a'+str(l)+'_'+['thin','spread'][k]
    t=time.perf_counter()
    cfg=['./screen.exe',1024,k*5,862110+991*k,60,6,10,stem,1,'none',l]
    with open(stem+'.csv','x') as f,open(stem+'.times','x') as err:
        subprocess.run(list(map(str,cfg)),stdout=f,stderr=err,check=True)
    print(stem,round(time.perf_counter()-t,1),Path(stem+'.times').read_text().splitlines()[-1],flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as ex:list(ex.map(run,[(l,k) for k in (0,1) for l in (0,1,2)]))
