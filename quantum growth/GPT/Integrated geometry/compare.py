import numpy as np,csv
from pathlib import Path
from mesh import solve,classes
def run(f):
    w=csv.writer(f)
    w.writerow('test seed K r time mode vertices tetra hops diffusion anisotropy hub residual ball2 ball4 ball8 L1 L2 L3'.split())
    seeds=[4201,6187,9907]
    def one(test,seed,k,r,t,mode,count,core):
        row=solve(seed,count,core,mode)
        w.writerow([test,seed,k,r,t,mode,*row]);f.flush()
        print(test,seed,k,r,t,mode,np.round(row[:6],4),flush=True)
    for k in [24,48]:
        for seed in seeds:
            for n in (1,2,4):
                for mode in ['refill','split']:
                    one('counts',seed,k,0,n,mode,np.full(27,n*(k+1)),k+1)
    for seed in seeds:
        uniform=np.random.default_rng(seed+108825).random(27)
        for r in [.85,.99,1.]:
            P=np.load(f'p48_{int(100*r)}_1.npy')
            for i in [0,len(P)-1]:
                count=1+(np.cumsum(P[i,classes],axis=1)<uniform[:,None]).sum(1)
                for mode in ['refill','split']:
                    one('diagnostic',seed,48,r,i*.25,mode,count,8)
if __name__=='__main__':
    with open('geometry.csv','x',newline='') as f:run(f)
