from heights import *
n,TM=4,15
for q in (.01,.02,.04,.08):
    for seed in (1,2):
        rng=np.random.default_rng(seed);h={}
        for x in itertools.product(range(n),range(n),range(n),range(6,10)):
            z=tuple(int(k) for k in (rng.random(4)<q))
            if any(z): h[x]=z
        w=Heights(n,TM,h);N=sum(map(sum,h.values()))
        try: p=price(w);print('density',q,'extra',N,'pieces not real',p[3],'not unique',p[1],'sum %.2f per extra event %.3f'%(p[0],p[0]/N),' %.0fs'%(time.time()-t0),flush=True)
        except np.linalg.LinAlgError: print('density',q,'extra',N,'flat piece',flush=True)
import math
print('order against disorder, per extra event:')
for r in (.01,.1,.5,1.,3.): print('  density %.2f  disorder gain %.2f'%(r,((1+r)*math.log(1+r)-r*math.log(r))/r),' weight gain of a sheet %.3f to %.3f'%(1.028*.0459,1.028*.0768))
