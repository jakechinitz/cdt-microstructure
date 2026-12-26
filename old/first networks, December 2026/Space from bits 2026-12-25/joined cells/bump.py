import sys
from swap import *
mode=int(sys.argv[1]);lumps=int(sys.argv[2]);L=int(sys.argv[3]);T=float(sys.argv[4]);t0=time.time();nm='ABCD'[mode]
f0=flatrows(L);n0=L**3
for seed_ in range(2):
    rng=np.random.default_rng(seed_+1);s=f0.copy()
    for q in range(lumps):
        while True:
            o=len(s);f=int(rng.integers(4*n0));b=join(s,f);v,e,_,_=base(b,-1,-1)
            # balanced swap keeps the bend of the web before the join
            want=base(s,-1,-1)[2:][1]-len(s);c=[z for z in swaps_near(b,o,f,want)] if False else None
            ms=[m for m in balanced(b,o,f,want)[1:]] if 'balanced' in globals() else None
            if ms:break
        s=change(b,ms[rng.integers(len(ms))])
    line=[];c=look(s,n0,rng);print(nm,'seed',seed_,'cells',len(s)//2,'lumps',lumps,'| start: lump links %d disturbed %.2f within 4 %.0f walk %.2f'%c,flush=True);tot=0
    for k in (10,30,100,300,1000):
        d,tr,lg,X=run(s,mode,k-tot,int(rng.integers(1<<30)),40000000 if len(s)<1500 else 20000000);tot+=d;c=look(s,n0,rng);print('   after %4d swaps: bend %4d | lump links %3d disturbed %.2f within 4 steps %5.1f walk dimension %.2f  (%.0fs)'%(tot,X,*c,time.time()-t0),flush=True)
        if tot<k or time.time()-t0>T:print('   stopped: %s'%('no more accepted swaps found' if tot<k else 'time'));break
    if time.time()-t0>T:break
