from diagnose import *
import time,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
def one(c):
    k,r=c;name=f"u512_{['thin','warm','spread'][k]}_16000_{r}"
    a=time.monotonic()
    cmd=['./job.exe','512',str(4 if k==2 else 0),str(78671+512+1991*k+541*r),'16000',str(300 if k==1 else 0),'8000',name]
    with open(name+'.csv','x') as f,open(name+'.moves','x') as g:
        subprocess.run(cmd,stdout=f,stderr=g,check=True)
    for ext in ('_0.txt','_0.wind'):assert (base/(name+ext)).read_bytes()==Path(name+ext).read_bytes()
    print(name,round(time.monotonic()-a,1),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as ex:list(ex.map(one,[(k,int(r)) for r in sys.argv[1:] for k in range(3)]))
