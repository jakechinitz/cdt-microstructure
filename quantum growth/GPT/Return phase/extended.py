from races import run,csv,time,np
with open('extended.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('cap alpha initial gt mean k l imbalance p_reached_or_above p_close largest_share last10 normerr energyerr'.split())
    for N,start,tmax in [(416,6,3.),(240,0,5.),(416,0,5.)]:
        for alpha in (0.,1.):
            t=time.monotonic()
            out=run(N,alpha,start,tmax)
            w.writerows([[N,alpha,start,*r] for r in out]);f.flush()
            print(N,start,alpha,out[-1],time.monotonic()-t,flush=True)
