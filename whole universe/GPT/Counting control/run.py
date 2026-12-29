from concurrent.futures import ThreadPoolExecutor
import time,subprocess,sys
def run(args):
    rep,p,on=args
    name='r%d_%s_%s'%(rep,'spread' if p else 'thin','on' if on else 'off')
    seed=862110+991*p+125681*rep
    cfg=['./control.exe',1024,p*5,seed,-6000,6,10,name,1,'none',1,on,.02 if rep else .0005]
    t=time.perf_counter()
    with open(name+'.csv','x') as f,open(name+'.times','x') as err:
        subprocess.run(list(map(str,cfg)),stdout=f,stderr=err,check=True)
    print(name,round(time.perf_counter()-t,1),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(4) as ex:
        for i in [int(s) for s in sys.argv[1:]]:
            list(ex.map(run,[(i,p,on) for p in range(2) for on in range(2)]))
