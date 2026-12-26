import numpy as np
from scipy.integrate import solve_ivp
R=[];cur=None
for l in open('/tmp/dev/fresh.out'):
    if l.startswith('RUN'):cur=(l.split(),[])
    elif l.startswith('END'):R.append((cur[0],np.array(cur[1],float)))
    elif cur:cur[1].append([float(x) for x in l.split()])
ps=[.002,.004,.008,.016]*2;kap=.656;hh=[]
for (h,D),p in zip(R,ps):
    t,K,E,B=D.T;V0=K[0];N=B[:3].sum();s=solve_ivp(lambda s,y:[y[1],3*kap*(N+p*(y[0]-V0))],(1,t[-1]),[V0,0],t_eval=t[1:],rtol=1e-8);w=(K[1:]/s.y[0])**(1/3);T=int(t[-1])
    print('p %.3f seed %s start %d width x%.1f births %s expected %.0f | web/law'%(p,h[7],N,(K[-1]/V0)**(1/3),h[9],N+p*(K[-2]-K[2])),' '.join('%.3f'%w[i-1] for i in(10,15,20,30,40,T) if i<=T),'worst %.1f%% (after tick 10 %.1f%%)'%(100*max(abs(w-1)),100*max(abs(w[9:]-1))))
