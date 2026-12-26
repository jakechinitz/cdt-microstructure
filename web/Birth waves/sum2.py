import numpy as np
k=.0459;dL=1.4548;dt=1/3
def go(n0,n1,H,count,far=4.):
    lam=3*k*H*H;Ls=(np.arange(n0,n1)+.5)*dL;Ts=sum(dL/(H*L) for L in Ls)
    N=int(2**np.ceil(np.log2(far*Ts/dt*2)));t=np.arange(1,N)*dt
    # smooth cut only on the total: small damping g, same for all histories of equal T
    g=1.5/Ts;F=np.ones(N,complex)
    for L in Ls:
        S=-3*k*L*dL**2/t-lam*L**3*t;a=np.zeros(N,complex);a[1:]=np.exp(1j*S-g*t)*(1. if not count else 1.)
        F*=np.fft.fft(a)/np.sqrt(N)
        F/=abs(F).max()
    A=np.fft.ifft(F);T=np.arange(N)*dt;A=A*np.exp(g*(T-Ts))
    A[T>far*Ts]=0
    w=.08*Ts;c=np.linspace(.2*Ts,2.5*Ts,231);s=np.array([abs((A*np.exp(-.5*((T-x)/w)**2)).sum()) for x in c]);p=c[s.argmax()]
    ph=6*k*H*Ls**2*dL
    print('H %.3f sizes %d to %d'%(H,n0,n1),'Einstein %.0f'%Ts,'surviving %.0f'%p,'miss %+.0f%%'%(100*(p/Ts-1)),'| best beyond 40%% away: %.3f of peak'%(s[abs(c-Ts)>.4*Ts].max()/s.max()),'| wave turns per birth, radians %.1f to %.1f'%(ph[0],ph[-1]),'| phase per tick max %.2f'%(lam*Ls[-1]**3*dt),flush=True)
for a in ((20,60),(10,30),(5,12)):
    for H in (.004,.006,.009): go(*a,H,False)
