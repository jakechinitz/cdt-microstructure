"""Pair evolution on every configuration k+l <= N. Real Chebyshev vectors; no symmetry restriction."""
import numpy as np
import csv, time, os
from scipy.sparse import coo_matrix,diags
from scipy.special import jv
from scipy.sparse.linalg import expm_multiply

def run(N,alpha,start,tmax=3.,verify=False,matched=None):
    a,b=2/3,4/3
    n,y=np.tril_indices(N+1)
    x=n-y; V=n+2
    l=np.flatnonzero(n<N)
    i=np.tile(l,2); j=np.r_[l+n[l]+1,l+n[l]+2]
    u=np.r_[x[l],y[l]]; v=np.r_[y[l],x[l]]
    w=(1.+u)*np.where(u<v,b,a)
    A=coo_matrix((w,(i,j)),shape=(len(n),)*2).tocsr()
    A=A+A.T
    D=(a+b)*(V-1)-(b-a)*np.maximum(1,abs(x-y))
    assert np.allclose((A@np.ones(len(n)))[l],D[l])
    diag=-1.98*V+alpha*(b-a)*np.maximum(1,abs(x-y))
    H=-A+diags(diag)
    init=np.zeros(len(n));init[np.flatnonzero((x==start)&(y==0))[0]]=1
    t=np.arange(.5,tmax+.1,.5)
    lo=min(diag-D);hi=max(diag+D);center=(hi+lo)/2.; scale=(hi-lo)/2.*1.001
    C=(H-center*diags(np.ones(len(n))))/scale
    order=int(np.ceil(t[-1]*scale+14*np.cbrt(t[-1]*scale)+25))
    k=np.arange(order+1)
    W=jv(k[:,None],t[None,:]*scale)
    W[1:]*=2; W[(k%4)==1]*=-1; W[(k%4)==2]*=-1
    U=np.zeros((len(t),len(n)),complex)
    prev=init;now=C@prev
    for z in range(order+1):
        if z==0: vec=prev
        else:
            if z>1:prev,now=now,2*(C@now)-prev
            vec=now
        w=W[z,:]
        out=U.imag if z%2 else U.real
        for i in np.flatnonzero(abs(w)>1e-17):out[i]+=w[i]*vec
    U*=np.exp(-1j*center*t)[:,None]
    if verify:
        ref=expm_multiply(-1j*t[-1]*H,init)
        assert np.max(abs(ref-U[-1]))<1e-10
    p=abs(U)**2
    norm=abs(p.sum(1)-1); energy=abs(np.sum(U.conj()*(H@U.T).T,axis=1)-init@(H@init))
    assert max(norm)<1e-9 and max(energy)<1e-8
    if matched is not None:
        for j in range(len(t)):
            for volume in range(3,81):
                select=V==volume
                mass=p[j,select].sum()
                if mass<1.e-8: continue
                matched.writerow([N,alpha,start,t[j],volume,mass,p[j,select]@abs(x[select]-y[select])/(mass*volume)])
    return np.column_stack([t,p@V,p@x,p@y,(p@abs(x-y))/(p@V),p[:,y>=x].sum(1),
         p[:,abs(x-y)<=1].sum(1),p@(np.maximum(x,y)+1)/(p@V),p[:,n>N-10].sum(1),norm,energy])
if __name__=='__main__':
    for alpha in [0.,1.]:run(24,alpha,6,tmax=1.,verify=True)
    with open('races.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('cap alpha initial gt mean k l imbalance p_reached_or_above p_close largest_share last10 normerr energyerr'.split())
        for N in (160,300):
            for start in [6,0]:
                for alpha in (0.,1.):
                    t0=time.monotonic()
                    results=run(N,alpha,start)
                    w.writerows([[N,alpha,start,*r] for r in results]);f.flush()
                    print(N,alpha,start,np.round(results[-1],6),round(time.monotonic()-t0,2),flush=True)
