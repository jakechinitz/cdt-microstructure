import sys
from swap import *
L=6;t0=time.time();T=float(sys.argv[2])
for th in map(float,sys.argv[1].split(',')):
    rng=np.random.default_rng(int(sys.argv[3]));s=flatrows(L);n0=L**3
    while True:
        o=len(s);f=int(rng.integers(o));b=join(s,f);ms=balanced(b,o,f,0)[1:]
        if ms:break
    s=change(b,ms[rng.integers(len(ms))]);tot=0;t1=time.time();out='theta %.2f:'%th;tries=0
    for k in(10,30,100,300,1000):
        d,tr,lg,X=run(s,2,k-tot,int(rng.integers(1<<30)),12000000,th);tot+=d;tries+=tr;c=look(s,n0,rng);out+=' | %d swaps bend %d links %d disturbed %.2f in4 %.0f walk %.1f'%(tot,X,*c)
        if tot<k or time.time()-t1>T:out+=' [%s, %.0fM tries]'%('few accepted' if tot<k else 'time',tries/1e6);break
    print(out,flush=True)
