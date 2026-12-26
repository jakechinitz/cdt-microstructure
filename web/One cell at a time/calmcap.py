from sad import *;import time;t0=time.time()
def solve(H,n0,n1,N,T,past,g,M,outer=5,dt=None):
    s=Run(H,n0,T,N,past,dt=T/M,n1=n1);dt=s.dt;n=np.exp(np.interp(s.t,[0,T],np.log([n0,n1])));B=s.base();G=(g*dt if np.isscalar(g) else g[0]*dt*n**3);r=np.minimum(np.full(M,N/M),.9*G);mu=np.zeros(2)
    for o in range(outer):
        if not np.isscalar(g): G=g[0]*dt*n**3;r=np.clip(r,-.95*G,.95*G)
        K=s.kernel(n);C=np.stack([np.ones(M),K[-1]]);rhs=np.array([N,n1-B[-1]]);KA=(K[1:]+K[:-1])/2;KV=(K[1:]-K[:-1])/dt
        def F(r,q):
            x=B+K@r;L=d*x;a=(L[1:]+L[:-1])/2;v=(L[1:]-L[:-1])/dt;z=np.clip(r/G,-1+1e-12,1-1e-12);p=np.arccos(z)
            gr=q*d*(KA.T@((3*k*v**2+3*s.lam*a**2)*dt)+KV.T@(6*k*a*v*dt))-p;HH=q*d*d*(KA.T@((6*s.lam*a*dt)[:,None]*KA)+KV.T@((6*k*a*dt)[:,None]*KV));X=q*d*d*KA.T@((6*k*v*dt)[:,None]*KV);HH=HH+X+X.T;HH[np.arange(M),np.arange(M)]+=1/np.sqrt(1-z*z)/G
            val=q*(3*k*a*v**2+s.lam*a**3).sum()*dt-(-(G*np.sin(p)-r*p)).sum()*(-1) if 0 else q*(3*k*a*v**2+s.lam*a**3).sum()*dt+(G*np.sin(p)-r*p-G).sum()
            return val,gr,HH,x
        for q in ((0,.02,.1,.3,1.) if o==0 else (1.,)):
            for it in range(80):
                val,gr,HH,x=F(r,q);R=np.r_[gr-C.T@mu,C@r-rhs];e=abs(R).max()
                if e<1e-8: break
                J=np.block([[HH,-C.T],[C,np.zeros((2,2))]]);D=np.linalg.solve(J,-R);f=1.;dr=D[:M];lim=np.where(dr>0,(G-r)/np.maximum(dr,1e-300),(-G-r)/np.minimum(dr,-1e-300));f=min(1.,.9*lim.min());m0=np.linalg.norm(R)
                while f>1e-6:
                    _,g2,_,_=F(r+f*dr,q);m1=np.linalg.norm(np.r_[g2-C.T@(mu+f*D[M:]),C@(r+f*dr)-rhs])
                    if m1<m0*(1-1e-4*f): break
                    f/=2
                r=r+f*dr;mu=mu+f*D[M:]
        n=np.interp(s.t,s.ts,x)
    s.x,s.r,s.err,s.W=x,r,e,F(r,1.)[0];return s
def go(nm,H,n0,n1,u1,past,g,M=180):
    N=n1-n0+u1;f=lambda T:solve(H,n0,n1,N,T,past,g,M)
    def En(T): h=.004*T;return (f(T+h).W-f(T-h).W)/(2*h)
    T0=np.log(n1/n0)/H;a,b=.9*T0,1.1*T0;ea,eb=En(a),En(b)
    for _ in range(5):
        c=min(max(b-eb*(b-a)/(eb-ea),.3*T0),2*T0);a,ea=b,eb;b,eb=c,En(c)
        if abs(b-a)<.003*T0: break
    R=f(b);x=R.x;s=R.ts;rate=np.gradient(np.log(x),s)/H;q=(52.5,60,70,85,100,120,140,160,180);print('%s H %.4f g %s | time %.0f (Einstein %.0f) energy %.2f left %.0e | rate / H'%(nm,H,g,b,T0,eb,R.err),[round(float(np.interp(z,x,rate)),2) for z in q],'| net births a link %.2f to %.2f  %.0fs'%(R.r.min()/R.dt,R.r.max()/R.dt,time.time()-t0),flush=True)

import warnings;warnings.filterwarnings('ignore')
print('rate / H at sizes 52.5, 60, 70, 85, 100, 120, 140, 160, 180 ; rows needed a link of time H n = 0.15 to 0.60')
go('fixed strength for all of space',.003,50,200,30,0,6.);go('fixed strength for all of space',.003,50,200,30,0,1.)
go('strength per place, 8 at n=100',.003,50,200,45,0,(8e-6,));go('strength per place, 3 at n=100',.003,50,200,45,0,(3e-6,))
