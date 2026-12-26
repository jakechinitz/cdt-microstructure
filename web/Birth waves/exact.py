import mpmath as mp
k=.0459;dL=1.4548
def cont(L,H):
    c=3*k*L*dL**2;M=3*k*H*H*L**3;s=mp.sqrt(c/M);p=2*mp.sqrt(c*M);z=1j*p
    return s,p,s*(mp.besselk(0,z)/mp.besselk(1,z)+2/z)
print('continuous time: size, phi, mean wait / Einstein wait')
for H in (.006,.0006):
    for n in (5,10,20,40,80,160,320):
        L=n*dL;s,p,m=cont(L,H);r=m/s;print('  H %.4f size %4d phi %8.1f  real %.3f imag %.3f'%(H,n,p,r.real,r.imag),' 1.5/phi %.3f'%(1.5/p))
# whole ticks, slow smooth cutoff extrapolated
import numpy as np
print('whole ticks:')
for H,n in ((.006,20),(.006,40),(.006,60),(.006,75),(.006,90),(.006,110),(.002,80),(.002,130),(.002,180)):
    L=n*dL;c=3*k*L*dL**2;M=3*k*H*H*L**3;dt=1/3;out=[]
    for g in (.002,.001,.0005):
        t=np.arange(1,int(45/g))*dt;w=np.exp(-1j*(c/t+M*t)-g*t/dt);out.append((t*w).sum()/w.sum())
    m=2*out[2]-out[1];s=dL/(H*L);print('  H %.3f size %d phi %.0f Einstein wait %.1f ticks, phase per tick %.2f | mean/Einstein real %.3f imag %.3f'%(H,n,6*k*H*L*L*dL,s/dt,M*dt,m.real/s,m.imag/s))
