"""Vary local sums in the gap-count generator. Units chosen so g=1."""
import numpy as np,csv
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import expm_multiply
from itertools import product
def output(tag,d,q,N,t,m,var,edge,noise):
    for x,v,sd,h,r in zip(t,m,np.sqrt(np.maximum(0,var)),edge,noise):
        yield (tag,d,q,N,x,v,sd,h,r)
def local(d,q,N,t,sign):
    # 1 line alternating or fixed strength per occupied gap
    n=np.arange(N+1,dtype=float)
    g=1+d*((-1)**n[:-1] if not sign else sign)
    e,U=eigh_tridiagonal(q*(1+n),-g*(1+n[:-1]))
    p=abs(U@(U[0,:,None]*np.exp(-1j*e[:,None]*t)))**2
    v=(1+n)@p
    return v,(1+n)**2@p-v*v,p[-8:].sum(0),abs(p.sum(0)-1)
def pair(d,q,N,t,diagnostics=False):
    # B independent neighbouring pairs. Evaluate a pair without projecting to its total height.
    a,b=np.tril_indices(N+1)
    x=a-b;y=b
    L=len(a)
    low=np.flatnonzero(a<N)
    i=np.tile(low,2)
    j=np.r_[low+a[low]+1,low+a[low]+2]
    z=np.r_[x[low],y[low]]
    v=np.r_[y[low],x[low]]
    # smaller to larger. If it fills a valley, give every gap enhanced strength, else reduced.
    r=-(z+1)*(1+d*np.where(z<v,1.,-1.))
    A=coo_matrix((r,(i,j)),shape=(L,L)).tocsr()
    H=A+A.T+diags(q*(2+a))
    init=np.zeros(L);init[0]=1
    p=abs(expm_multiply(-1j*H,init,start=t[0],stop=t[-1],num=len(t)))**2
    m=p@(2+a)
    if diagnostics:
        rough=p@np.maximum(1,abs(x-y))
        available=2*m-2-2*d*rough
        slack=available+q*(m-2)
        assert min(slack)>-1.e-8
        return m,rough,slack,p[:,a>N-8].sum(1)
    return m,p@(2.+a)**2-m*m,p[:,a>N-8].sum(1),abs(p.sum(1)-1)
if __name__=='__main__':
    with open('variation.csv','x',newline='') as f:
        w=csv.writer(f)
        w.writerow('law,d,q_over_g,cutoff,gt,V,sd,edge_per_unit,norm_error'.split(','))
        for q in [0.,-1.98]:
            for d in [0.,.01,.05,.10,.25,.5]:
                t=np.linspace(0,2.5,51)
                for N in [320,640]:
                    a,b,c,h=local(d,q,N,t,0)
                    w.writerows(output('alternating',d,q,N,t,20*a,20*b,c,h))
                    if q==0. or d<=.1:
                        def exact(g):
                            z=np.sqrt(complex(4*g*g-q*q))
                            n=(2*g*np.sinh(z*t/2)/z).real**2 if abs(z)>1e-10 else (g*t)**2
                            return n+1,n*(n+1)
                        m,s=exact(1+d);n,r=exact(1-d)
                        if N==640:w.writerows(output('fixed',d,q,'exact',t,10*(m+n),10*(r+s),0*t,0*t))
                f.flush()
                for N in [112,208]:
                    a,b,c,h=pair(d,q,N,t)
                    w.writerows(output('neighbours',d,q,N,t,10*a,10*b,c,h))
                print(q,d,'neighbour V(1.5,2)',a[[30,40]]*10,'edge',c[[30,40]],flush=True)
                f.flush()
