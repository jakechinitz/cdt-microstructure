from runs import *
from scores import load
import numpy as np
def name(l,k,quick):
    return ('smoke' if quick else 'length')+str(l)+'_'+['thin','spread'][k]
def one(cfg):
    l,k,quick=cfg;s=name(l,k,quick)
    cmd=['./scan.exe',512,4*k,734741+17*512+107*k,-300 if quick else -10000,6,10,s,1,'none',l]
    start=time.perf_counter()
    with open(s+'.csv','x') as out,open(s+'.times','x') as err:
        subprocess.run(list(map(str,cmd)),stdout=out,stderr=err,check=True)
    if l==1:
        a,_=load(s);b,_=load('u512_'+['thin','spread'][k])
        assert np.array_equal(a,b[:len(a)])
    print(s,round(time.perf_counter()-start,1),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(one,[(l,k,sys.argv[1]=='quick') for k in [0,1] for l in [0,1,2]]))
