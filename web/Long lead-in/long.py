from sad import *;import time;t0=time.time()
def rep(nm,H,n0,T,N,past,dt=1.5,**kw):
    R=Run(H,n0,T,N,past,dt=dt).solve(**kw);x=R.x.real;s=R.ts;n1=x[-1]
    lo,hi=x[0]*1.0,None;tl=n1  # inside: after the first birth's delay, before the last delay
    ok=(s>n0)&(s<T-n1);rate=np.gradient(np.log(x),s)/H;u=x**1.5;law=np.gradient(np.gradient(u,s),s)/u/(2.25*H*H)
    print('%s | H %.3f size %d to %.0f, err %.0e outer %d, fewest births per link %.3f, wobble of the complex part %.2f'%(nm,H,n0,n1,R.err,R.out,R.r.real.min()/dt,abs(R.x.imag/x).max()));
    pr=[q for q in np.linspace(s[ok][0],s[ok][-1],8)]
    print('    time     '+' '.join('%6.0f'%q for q in pr));print('    size     '+' '.join('%6.0f'%np.interp(q,s,x) for q in pr));print('    rate / H '+' '.join('%6.2f'%np.interp(q,s,rate) for q in pr));print('    law / 1  '+' '.join('%6.2f'%np.interp(q,s,law) for q in pr),' %.0fs'%(time.time()-t0),flush=True);return R
import sys
for nm,p in (('A at rest',0),('B half',.5),('C double',2.),('D triple',3.)): rep(nm,.003,50,750,190,p)
rep('A at rest',.004,50,600,190,0);rep('A at rest',.002,50,1100,190,0,dt=2.2)
