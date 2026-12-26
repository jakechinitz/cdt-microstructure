from sad import *;import time;t0=time.time()
# births step with total kept: e^{i g sin p} per link of time: rows added or removed; rate r = g cos p
class Two(Run):
    v=False
    def solve(s,g=2.,steps=16,outer=3):
        M,dt=s.M,s.dt;n=np.full(M,float(s.n0));r=np.full(M,s.N/M,complex);mu=1j*np.arccos(r[0]/dt/g+0j);nu=0j;B=s.base()
        for o in range(outer):
            K=s.kernel(n)
            for q in (np.linspace(0,1,steps+1)[1:]**2 if o==0 else [1.]):
                for it in range(25):
                    x=B+K@r;L=d*x;a=(L[1:]+L[:-1])/2;v=(L[1:]-L[:-1])/dt;fa=(3*k*v**2+3*s.lam*a**2)*dt;fv=6*k*a*v*dt;gL=np.zeros(M+1,complex);gL[1:]+=fa/2+fv/dt;gL[:-1]+=fa/2-fv/dt
                    z=r/dt/g;G=1j*np.arccos(z)+1j*q*d*(K.T@gL)-mu-nu*K[-1];R=np.concatenate([G,[r.sum()-s.N],[x[-1]-s.n1]]);e=abs(R).max()
                    if e<1e-8: break
                    haa=6*s.lam*a*dt;hav=6*k*v*dt;hvv=6*k*a*dt;KA=(K[1:]+K[:-1])/2;KV=(K[1:]-K[:-1])/dt;X=KA.T@(hav[:,None]*KV);HH=KA.T@(haa[:,None]*KA)+KV.T@(hvv[:,None]*KV)+X+X.T
                    J=np.zeros((M+2,M+2),complex);J[:M,:M]=1j*q*d*d*HH;J[np.arange(M),np.arange(M)]+=-1j/np.sqrt(1-z*z)/(dt*g);J[:M,M]=-1;J[M,:M]=1;J[:M,M+1]=-K[-1];J[M+1,:M]=K[-1]
                    D=np.linalg.solve(J,-R);f=min(1,.25*g*dt/max(1e-12,abs(D[:M]).max()));r=r+f*D[:M];mu+=f*D[M];nu+=f*D[M+1]
                if s.v: print('   strength %.3f tries %d left %.1e rate %.2f to %.2f'%(q,it,e,r.real.min()/dt,r.real.max()/dt),flush=True)
                if e>1: s.err=e;s.x=x;s.r=r;s.lnA=np.nan;return s
            n=np.interp(s.t,s.ts,x.real)
        s.x,s.r,s.err=x,r,e;p=np.arccos(r/dt/g);s.lnA=-1j*(3*k*a*v**2+s.lam*a**3).sum()*dt+1j*dt*(g*np.sin(p)-r/dt*p).sum();return s
def go(nm,H,n0,n1,u1,past,g,M=260):
    N=n1-n0+u1;f=lambda T:Two(H,n0,T,N,past,dt=T/M,n1=n1).solve(g)
    def En(T): h=.004*T;return -((f(T+h).lnA-f(T-h).lnA)/(2*h)).imag
    T0=np.log(n1/n0)/H;a,b=.85*T0,1.1*T0;ea,eb=En(a),En(b)
    for _ in range(5):
        c=min(max(b-eb*(b-a)/(eb-ea),.3*T0),2*T0);a,ea=b,eb;b,eb=c,En(c)
        if abs(b-a)<.003*T0: break
    R=f(b);x=R.x.real;s=R.ts;rate=np.gradient(np.log(x),s)/H;q=(52.5,60,70,85,100,120,140,160,180);print('%s H %.4f g %g | time %.0f (Einstein %.0f) energy %.2f err %.0e | rate / H at sizes'%(nm,H,g,b,T0,eb,R.err),q,[round(float(np.interp(z,x,rate)),2) for z in q],'| smallest net rate %.3f  imaginary part %.1e  %.0fs'%(R.r.real.min()/R.dt,abs(R.x.imag).max(),time.time()-t0),flush=True)
