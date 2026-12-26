"""Exact ensemble without a volume window. Each history has at least one slab."""
import numpy as np,csv
from capped import data
def evaluate(seed,scale):
    V,G,F,cap,b=data(seed,scale)
    v=V[4:];f=F[4:]
    T=np.exp(-G[4:,4:]-.5*(f[:,None]+f[None,:]))
    rho=np.linalg.eigvalsh(T)[-1]
    if rho>=1:return [seed,scale,rho,*([np.nan]*9)]
    R=np.linalg.inv(np.eye(len(T))-T);h=R[0]
    Z=h[0]-1
    duration=h@T@h/Z
    mean=2*cap+(h*v)@T@h/Z
    # First hit of the upper set from origin, then unrestricted return to origin.
    def reach(c):
        m=c-4
        r=np.linalg.inv(np.eye(m)-T[:m,:m])
        return (r[0]@T[:m,m:]@h[m:])/Z
    p0=T[0,0]/(1-T[0,0])/Z
    assert abs(reach(5)+p0-1)<1.e-10
    return [seed,scale,rho,1/(rho/scale),duration,mean,p0,reach(6),reach(8),reach(10),reach(16),reach(24)]
if __name__=='__main__':
    with open('no_budget.csv','x',newline='') as file:
        w=csv.writer(file);w.writerow('seed scale rho critical_scale duration mean_volume floor_only reach6 reach8 reach10 reach16 reach24'.split())
        for seed in range(4):
            for scale in [.5,1,2,3]:
                a=evaluate(seed,scale);w.writerow(a)
                if scale==1:print(np.array(a))
