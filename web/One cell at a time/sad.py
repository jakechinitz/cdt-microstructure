import numpy as np
k=.0459;d=1.4548
def IH(x): # chance that three waits, each even on 0..1, add to less than x
    x=np.clip(x,0,3);return (x**3-3*np.clip(x-1,0,None)**3+3*np.clip(x-2,0,None)**3)/6
class Run:
    def __init__(s,H,n0,T,N,past=0.,dt=1.,w=None,n1=None,u0=0):
        s.H,s.n0,s.T,s.N,s.dt=H,n0,T,N,dt;s.M=int(round(T/dt));s.t=(np.arange(s.M)+.5)*dt;s.ts=np.arange(s.M+1)*dt;s.w=w;s.n1=n1;s.past=past;s.lam=3*k*H*H;s.u0=u0
    def kernel(s,n): # n(t) at births
        a=s.ts[:,None]-s.t[None]
        if s.w: return np.where(a>0,1-np.exp(-np.clip(a,0,None)/s.w),0)
        return IH(np.clip(a,0,None)*3/n[None])
    def base(s):
        b=np.full(s.M+1,float(s.n0))
        if s.u0: b=b+s.u0*(1-np.exp(-s.ts/s.w))
        if s.past:
            h=s.past*s.H;tb=-np.arange(.5,4*s.n0,1.)*s.dt   # births before the run at the steady number that gives n0 e^{ht}
            # steady: starts X(t)=c e^{ht}, size n = c e^{ht} * mean(e^{-h delay})
            nn=s.n0*np.exp(h*tb);dl=np.linspace(0,3,3001);pd=np.diff(IH(dl));m=(pd*np.exp(-h*(dl[1:]+dl[:-1])/2*s.n0/3)).sum();r=h*nn/m*s.dt
            fr=IH(np.clip(s.ts[:,None]-tb[None],0,None)*3/nn[None])-IH(np.clip(-tb[None],0,None)*3/nn[None]);b=b+(fr*r).sum(1)
        return b
    def solve(s,steps=24,outer=4,verbose=False,g=1.,count=1.):
        M,dt=s.M,s.dt;n=np.full(M,float(s.n0));y=np.full(M,np.log(s.N/M),complex);mu=0j;nu=0j;B=s.base();con=2 if s.n1 else 1
        for o in range(outer):
            K=s.kernel(n)
            for q in (np.linspace(0,1,steps+1)[1:]**2 if o==0 else [1.]):
                for it in range(60):
                    r=np.exp(y);x=B+K@r;L=d*x;a=(L[1:]+L[:-1])/2;v=(L[1:]-L[:-1])/dt
                    # F = sum 3k a v^2 dt + lam a^3 dt
                    fa=(3*k*v**2+3*s.lam*a**2)*dt;fv=6*k*a*v*dt
                    gL=np.zeros(M+1,complex);gL[1:]+=fa/2+fv/dt;gL[:-1]+=fa/2-fv/dt
                    G=count*(y-np.log(g*dt))+1j*q*d*(K.T@gL)-mu-(nu*K[-1] if s.n1 else 0)
                    R=[G,[r.sum()-s.N]]+([[x[-1]-s.n1]] if s.n1 else [])
                    R=np.concatenate(R);e=abs(R).max()
                    if e<1e-8: break
                    haa=6*s.lam*a*dt;hav=6*k*v*dt;hvv=6*k*a*dt
                    KA=(K[1:]+K[:-1])/2;KV=(K[1:]-K[:-1])/dt
                    HH=KA.T@(haa[:,None]*KA)+KV.T@(hvv[:,None]*KV);X=KA.T@(hav[:,None]*KV);HH=HH+X+X.T
                    J=np.zeros((M+con,M+con),complex);J[:M,:M]=1j*q*d*d*HH*r[None];J[np.arange(M),np.arange(M)]+=count;J[:M,M]=-1;J[M,:M]=r
                    if s.n1: J[:M,M+1]=-K[-1];J[M+1,:M]=K[-1]*r
                    D=np.linalg.solve(J,-R);f=min(1,1./max(1e-9,abs(D[:M]).max()));y=y+f*D[:M];mu+=f*D[M]
                    if s.n1: nu+=f*D[M+1]
                if verbose: print('  strength %.3f tries %d left %.1e'%(q,it,e))
            n0=n;n=np.interp(s.t,s.ts,x.real);
            if s.w or abs(n-n0).max()<.02: break
        s.x,s.r,s.err,s.mu=x,r,e,mu;s.out=o
        F=(3*k*a*v**2+s.lam*a**3).sum()*dt;s.lnA=-1j*F+count*(r-r*(y-np.log(g*dt))).sum();s.E=None
        return s
if __name__=='__main__':
    import time;t0=time.time()
    # check on the exponential stand-in, total time summed: stationary in T
    def dW(T): 
        h=.5;return ((Run(.006,100,T+h,20+27-22,dt=1/3 if 0 else (T+h)/90,w=37.4,n1=120,u0=22).solve().lnA-Run(.006,100,T-h,25,dt=(T-h)/90,w=37.4,n1=120,u0=22).solve().lnA)/(2*h))
    for T in (24,27,30,33,36): 
        R=Run(.006,100,T,25,dt=T/90,w=37.4,n1=120,u0=22).solve();x=R.x;ta=np.interp(104,x.real,R.ts);tb=np.interp(112,x.real,R.ts);print('stand-in T %d energy left %.2f%+.2fi | time 104 to 112: %.2f (Einstein %.2f) err %.0e  %.0fs'%(T,*(lambda z:(-z.imag,z.real))(dW(T)),tb-ta,np.log(112/104)/.006,R.err,time.time()-t0),flush=True)
