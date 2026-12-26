import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
def run(V0,q,law,N,ts,g=.05):
    V=np.arange(V0,V0+N,dtype=float)
    # additions from V: V places; removals from V+1: extra units above the seed
    J={'both':g*np.sqrt((V[:-1])*(V[:-1]-V0+1)),'level':g*V0*np.ones(N-1)}[law]
    H=diags([-J,q*V,-J],[-1,0,1]).tocsc().astype(complex);x=np.zeros(N,complex);x[0]=1;out=[]
    Y=expm_multiply(-1j*H,x,start=0,stop=ts[-1],num=len(ts),endpoint=True)
    p=abs(Y)**2;m=p@V;sd=np.sqrt(p@V**2-m**2);return m,sd,p.sum(1),p[:,-20:].sum(1)
ts=np.linspace(0,30,7)
for q in (0,.05,-.05,.08,.1,.12):
    for N in (4000,8000):
        m,sd,n,e=run(20,q,'both',N,ts);w=np.sqrt(complex(4*.05**2-q*q));pred=20+20*(2*.05/w*np.sinh(w*ts/2)).real**2 if abs(w)>1e-9 else 20+20*(.05*ts)**2
        print('q %5.2f cutoff %d: V'%(q,N),np.round(m,2),'| formula',np.round(pred,2),'| spread/V %.2f total %.1e edge %.0e'%(sd[-1]/m[-1],abs(n-1).max(),e.max()),flush=True)
m,sd,n,e=run(20,0,'level',4000,ts);print('J level: V',np.round(m,1))
