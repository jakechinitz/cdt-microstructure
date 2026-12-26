import numpy as np
k=.0459;dL=1.4548;dt=1/3
print('whole ticks, slower growth: mean wait / Einstein wait')
for H,Ls in ((1e-4,(300,600,1200,3000)),(1e-6,(3000,8000,14000,40000,100000))):
    for L in Ls:
        c=3*k*L*dL**2;M=3*k*H*H*L**3;s=dL/(H*L);o=[]
        for d in (.04,.02,.01):
            g=d*min(M,3)*1.;N=int(min(4e6,40/(g*dt)));t=np.arange(1,N)*dt
            w=np.exp(-1j*(c/t+M*t)-g*t);o.append((t*w).sum()/w.sum()/s)
        a=2*o[1]-o[0];b=2*o[2]-o[1];m=(4*b-a)/3
        print('  H %.0e L %6d phi %8.1f wait %.0f ticks, phase per tick %.3f | real %.3f imag %.3f'%(H,L,6*k*H*L*L*dL,s/dt,M*dt,m.real,m.imag))
