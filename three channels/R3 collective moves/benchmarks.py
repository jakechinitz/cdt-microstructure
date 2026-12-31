from trial2 import *
from random import Random
def info(pack,keys=None):
 h,v,p=pack
 t=40;degree=np.bincount(p[:,1:6].ravel())
 if keys is None:keys=v[np.argsort(degree)[-30:],0]
 idx={k:i for i,k in enumerate(keys)}
 scores=np.zeros(30);mp=np.zeros(t)
 np.maximum.at(mp,v[:,1],degree)
 for j in np.flatnonzero(np.isin(v[:,0],keys)):scores[idx[v[j,0]]]=degree[j]
 x=v[p[:,1:6],1];x.sort(axis=1)
 g=x[(x[:,0]==x[:,3]) | (x[:,1]==x[:,4]),2]
 vol=np.bincount(g,minlength=t);assert vol.sum()==sum((x[:,0]==x[:,3]) | (x[:,1]==x[:,4]))
 return keys,vol,mp,scores
def trial(data,cp,seed,horizon,code,initial,full):
 n=int(cp[-1]*1.76);ns=int(n*.175) if 'S' in code else 0;nt=int(n*.5) if 'T' in code else 0
 g=ref.Geometry(data) if code=='H' else Geo(data)
 r='';tot=np.zeros(40,'i8')
 t=time.perf_counter()
 for j in range(horizon):
    if code=='H':
        r,s=g.step(cp,n,seed,r);tot[:21]+=s.ravel()
    else:
        r,s=g.go(cp,seed,r,n,ns,nt);tot+=s
 sec=time.perf_counter()-t
 end=g.pack()
 if full:g.audit()
 keys,v,m,k=initial;_,vol,peak,deg=info(end,keys)
 dv=vol-v
 return dict(arm=code,seed=seed,sec=sec,horizon=horizon,sp=int(tot[25]),tm=int(tot[30]),N41=int(vol.sum()),broad=float(np.sum(abs(np.fft.rfft(dv)[1:3])**2)),profile=float(dv@dv),peak=float(np.sum((peak-m)**2)),core=float(np.sum(((deg-k)/k)**2)),lost=int(sum(deg==0)),rng=r)
def run(job):
 N,i,horizon,reps,codes,base=job
 data,cp=data_for(N,i)
 initial=info(data)
 for b in range(reps):
    seed=base+i*10000+b
    seq=list(codes);Random(seed).shuffle(seq)
    rr=[trial(data,cp,seed,horizon,code,initial,b==0) for code in seq]
    if 'H' in seq and 'F' in seq:
        x,y=[rr[seq.index(c)] for c in ('H','F')]
        for k in ['rng','N41','broad','profile','peak','core','lost']:assert x[k]==y[k]
    yield dict(N=N,web=i+1,cp=cp.tolist(),round=b,data=rr)
def trialjob(job):
 for row in run(job):print(json.dumps(row),flush=True)
if __name__=='__main__':
 N,h,reps,base=map(int,sys.argv[1:5])
 with ThreadPoolExecutor(2) as pool:
    list(pool.map(trialjob,[(N,i,h,reps,sys.argv[5:],base) for i in (0,1)]))
