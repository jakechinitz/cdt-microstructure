import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp
def lyap(r,s):
    P=(np.arange(400)+.5)*2*np.pi/400  # p' = -(q-2cos p), dG'/dt = -2 sin p G'
    f=lambda t,y:np.r_[2*r+2*np.cos(y[:400]),-2*np.sin(y[:400])]
    y=solve_ivp(f,(0,s),np.r_[P,0*P],rtol=1e-9,atol=1e-9).y[:,-1];return -y[400:].mean(),np.log(np.exp(-y[400:]).mean()),y[400:].var()
N=2600;k=np.arange(N)
for r in (.85,.99):
    e,Q=eigh_tridiagonal(-2*r*k.astype(float),-(k[:-1]+1.))
    for s,T in ((.25,16),(.5,5)):
        U=abs((Q*np.exp(-1j*e*s))@Q.T)**2;p=np.zeros(N);p[40]=1;l,m,v=lyap(r,s);o=[]
        for t in range(1,T+1):
            p=U@p
            if t in (1,T//4,T//2,T): o.append((t,np.exp((p*np.log(k+.5)).sum())/40.5,int(np.searchsorted(p.cumsum(),.5))/40,p@k/40,p[41:].sum()))
        print('r %.2f tick %.2f: theory ln V a tick %.4f (s^2 %.4f)'%(r,s,l,s*s),'| measured %.4f'%(np.log(o[-1][1])/T),'| mean a tick theory %.3f'%m,'| (tick, typical x, median x, mean x, share larger)',[tuple(round(float(y),2) for y in x) for x in o],'top %.0e'%p[-200:].sum(),flush=True)
