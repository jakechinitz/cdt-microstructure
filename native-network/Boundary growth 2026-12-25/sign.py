import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
import csv,sys
def check(seed,L,T,s=.003,p=.75):
    z=np.load(f'joint_{seed}.npz')
    v=z['v'][4:];B=z['B'][4:,4:];M=4/3*L**4*np.sqrt(9/(24*np.pi))
    n=len(v);mu=np.log(np.gradient(np.sqrt(z['v']))[4:])
    A=B/(2*.9975)+mu[:,None]
    ii,jj=np.where(np.isfinite(A))
    w=A[ii,jj];g=v/M;uu=g[ii]
    u=uu-v[0]/M
    c=np.cos(2*np.pi*np.arange(T)/T)-p*np.cos(np.pi/T)
    # even-period length-two cycle (for odd T add one self-loop)
    cost=(A[ii,jj]+A[jj,ii])*(T//2)+(T%2)*A[ii,ii]
    mass=(uu+g[jj])*(T//2)+(T%2)*uu
    rank=cost-.5*((mass-1)/s)**2
    a=rank.argmax();low=rank[a];pair=(ii[a]+4,jj[a]+4)
    def upper(x):
        al,be=x*1e4
        h=np.zeros(n)
        ww=w+be*uu
        for ct in c:
            h=np.log(np.bincount(jj,np.exp(h[ii]+ww+al*ct*u-h.max()),minlength=n))+h.max()
        return (logsumexp(h)+np.log(T)-be+.5*(be*s)**2-low)/1.e4
    opt=minimize(upper,[.6,-.5],method='Nelder-Mead',bounds=((0,5),(-5,1)),options={'xatol':2e-5})
    al,be=opt.x*1.e4
    # final evaluation via stable logaddexp with arbitrary exponents
    h=np.zeros(n)
    for ct in c:
        a0=np.full(n,-np.inf)
        np.logaddexp.at(a0,jj,h[ii]+w+be*uu+al*ct*u)
        h=a0
    high=logsumexp(h)+np.log(T)-be+.5*(be*s)**2
    print(seed,L,T,p,pair,round(low,1),round(high,1),'log10 bound',round((high-low)/np.log(10),2),flush=True)
    return [seed,L,T,p,s,*pair,low,high,al,be,(high-low)/np.log(10)]
if __name__=='__main__':
    with open(sys.argv[1],'x',newline='') as f:
        w=csv.writer(f);w.writerow('seed L T moment sigma i j log_lower log_upper alpha beta log10_bound'.split())
        for seed,L,T in [(0,80,166),(0,40,83),(1,80,166),(2,80,166),(3,128,265)]:
            w.writerow(check(seed,L,T))
