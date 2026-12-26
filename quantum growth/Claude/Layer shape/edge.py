import numpy as np,time
from scipy.linalg import eigh_tridiagonal
t0=time.time()
def evo(J,q,ts,N):
    e,Q=eigh_tridiagonal(q*np.arange(N,dtype=float),-J[:N-1]);k=np.arange(N)+1.;m=[];b=0
    for t in ts: p=abs(Q@(np.exp(-1j*e*t)*Q[0]))**2;m.append(p@k);b=p[-N//50:].sum()
    return np.array(m),b
pred=lambda q,d:np.sqrt(max((q*q-4*d*d)*(4-q*q),0))/abs(q) if q else 0.
alt=lambda N,d:(np.arange(N)+1.)*(1+d*(-1.)**np.arange(N))
def rate(J,q,w,N,c=5.):
    T=c/w;h=.5/w;ts=[T-3*h,T-2*h,T-h,T];m,b=evo(J,q,ts,N);return np.log((m[3]-m[2])/(m[1]-m[0]))/(2*h),m[-1],b
for q,d in ((-1.9,0),(-1.9,.1),(-1.9,.3),(-1.9,.5),(-1.7,.3),(-1.4,.3),(-1.4,.5)):
    w=pred(q,d);r=[rate(alt(N,d),q,w,N) for N in (2000,3000)]
    print('q %.1f d %.1f: rate %.3f %.3f  predicted %.3f  even web %.3f | mean %.0f edge %.0e  %.0fs'%(q,d,r[0][0],r[1][0],w,np.sqrt(4-q*q),r[1][1],r[1][2],time.time()-t0),flush=True)
for q,d in ((-.5,.5),(0,.3)): m,b=evo(alt(2000,d),q,np.linspace(0,30,61),2000);print('inside gap q %.1f d %.1f: most ever %.2f, last %.2f edge %.0e'%(q,d,m.max(),m[-1],b),flush=True)
rng=np.random.default_rng(3)
for q,w in ((-1.9,.6245),(-1.98,.2821),(0,2.)):
    for d in (.1,.3):
        o=[rate((np.arange(2000)+1.)*(1+d*rng.uniform(-1,1,2000)),q,w,2000,4.5 if q else 5.) for _ in range(8)]
        print('random q %.2f d %.1f: rate/even %s  mean units %s'%(q,d,np.round([a[0]/w for a in o],2).tolist(),np.round([a[1] for a in o]).tolist()),'edge %.0e'%max(a[2] for a in o),flush=True)
