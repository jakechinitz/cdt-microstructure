import numpy as np
from scipy.integrate import solve_ivp
import io,contextlib,sys
sys.argv=['x','live.out']
with contextlib.redirect_stdout(io.StringIO()):exec(open('/tmp/dev/kappa.py').read())
kap=np.mean(out['A']+out['B']);rho=np.mean([np.mean((D[:,2]/D[:,1])[-20:]) for h,D in R if h[1] in 'AB']);print('from A and B only: kappa %.3f, events per unit %.3f'%(kap,rho))
for h,D in R:
    if h[1] not in 'CD':continue
    t,K,E,B=D.T;V0=K[0];N=B[:3].sum();c=.015 if h[1]=='C' else .02;L=(lambda V:1.) if h[1]=='C' else (lambda V:(V/V0)/((V/V0)+6));dL=(lambda V:0.) if h[1]=='C' else (lambda V:6/V0/((V/V0)+6)**2)
    f=lambda s,y:[y[1],3*kap*N+3*kap*rho*c*y[2],dL(y[0])*y[1]*y[0]/6+L(y[0])*y[1]/3]
    s=solve_ivp(f,(1,t[-1]),[V0,0,0],t_eval=t[1:],rtol=1e-8);w=(K[1:]/s.y[0])**(1/3)
    nob=solve_ivp(lambda s,y:[y[1],3*kap*N],(1,t[-1]),[V0,0],t_eval=t[1:]).y[0]
    print('%s seed %s start births %d width x%.2f | web/Friedmann width at ticks 10,20,30,40,last:'%(h[1],h[7],N,(K[-1]/V0)**(1/3)),' '.join('%.3f'%w[i-1] for i in(10,20,30,40,int(t[-1]))),'| worst %.1f%% | matter only would give x%.2f'%(100*max(abs(w-1)),(nob[-1]/V0)**(1/3)))
