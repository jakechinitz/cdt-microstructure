from sad import *;import time,sys;t0=time.time()
def solveT(H,n0,n1,u1,past,M=360,**kw):
    N=n1-n0+u1;f=lambda T:Run(H,n0,T,N,past,dt=T/M,n1=n1).solve(steps=16,outer=3,**kw)
    def E(T):
        h=.004*T;a,b=f(T+h),f(T-h);return -((a.lnA-b.lnA)/(2*h)).imag   # energy
    T0=np.log(n1/n0)/H;a,b=.8*T0,1.1*T0;ea,eb=E(a),E(b)
    for _ in range(5):
        c=b-eb*(b-a)/(eb-ea);c=min(max(c,.3*T0),2.*T0);a,ea=b,eb;b,eb=c,E(c)
        if abs(b-a)<.003*T0: break
    return f(b),b,eb,T0
def rep(nm,H,n0,n1,u1,past,**kw):
    R,T,e,T0=solveT(H,n0,n1,u1,past,**kw);x=R.x.real;s=R.ts;rate=np.gradient(np.log(x),s)/H;u=x**1.5;law=np.gradient(np.gradient(u,s),s)/u/(2.25*H*H);r=R.r.real/R.dt
    print('%s | H %.4f size %d to %d, u1 %d | time %.0f (Einstein %.0f) energy %.2f err %.0e | births negative during %.0f%% of the time, all before %.0f or after %.0f'%(nm,H,n0,n1,u1,T,T0,e,R.err,100*(r<0).mean(),max([0]+list(R.t[(r<0)&(R.t<T/2)])),min([T]+list(R.t[(r<0)&(R.t>T/2)]))))
    q=[n0*1.05]+[z for z in (60,70,85,100,120,140,160,180) if n0*1.05<z<n1];g=lambda y:[np.interp(z,x,y) for z in q]
    print('    size     '+' '.join('%6.0f'%z for z in q));print('    rate / H '+' '.join('%6.2f'%z for z in g(rate)));print('    law      '+' '.join('%6.2f'%z for z in g(law)),' %.0fs'%(time.time()-t0),flush=True)
if __name__=='__main__':
    for nm,p in (('A at rest',0),('B half',.5),('C double',2.),('D triple',3.)): rep(nm,.003,50,200,45,p)
