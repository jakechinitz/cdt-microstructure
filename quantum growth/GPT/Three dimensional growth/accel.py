"""Exact initial volume acceleration on a simple z-regular graph for products.
No mean-field closure: the off-site terms of the commutator are included."""
import numpy as np,csv
from scipy.sparse import coo_matrix
def packet(K):
    s=K**(1/3)
    x=np.arange(max(0,int(K-10*s)),int(K+10*s)+2,dtype=float)
    f=np.exp(-((x-K)/s)**2/4);f[0 if x[0]>0 else -1]=0;f[-1]=0
    return x,f/np.linalg.norm(f)
def analytic(x,f,z):
    p=f**2;h=1/(1+z/2)
    k=x[:,None];l=x[None,:]
    mu=np.minimum(k,l)@p
    mup=np.minimum(k+1,l)@p
    # conditional expectation of the square without subtracting two large variances
    # d=1 if neighbour is strictly taller. min(k+1,l)=min(k,l)+d.
    prob=(l>k)@p
    plus=h*(x+1+.5*z*mup)
    back=h*(x+.5*z*mu)
    da=h*(1+.5*z*prob)
    var_change=2*x*prob+prob-prob*(mu+mup)
    Cdiag=p@(da*(plus+back)+.25*z*h*h*var_change)
    move=f*np.r_[f[1:],0]
    A=2*move@plus
    # path k,l -> k+1,l-1 through the two different orders
    # forward then backward minus backward then forward
    val=(l>k)*(k+1+.5*(k+1+(z-1)*mup[:,None]))+(l<=k+1)*(l+.5*(np.minimum(k,l)+(z-1)*mu[None,:]))
    Ccross=z*.5*h*h*(move@val@np.r_[0,move[:-1]])
    return p@(x+1),A,Cdiag+Ccross
def direct(B,E,f):
    L=len(f);p=np.indices((L,)*B,dtype=np.int32).reshape(B,-1)
    nb=[[j for j in range(B) if tuple(sorted([i,j])) in E] for i in range(B)]
    h=1/(1+.5*len(nb[0]))
    a=np.prod(f[p],axis=0);v=p.sum(0)+B
    forward=np.zeros_like(a);back=np.zeros_like(a)
    for i in range(B):
        b=np.flatnonzero(p[i]<L-1);j=b+L**(B-i-1)
        k=p[i,b]+1
        val=h*(k+.5*np.minimum(p[nb[i]][:,b],k).sum(0))
        forward[j]+=val*a[b];back[b]+=val*a[j]
    return np.array([(a*a)@v,a@(forward+back),forward@forward-back@back])/B
if __name__=='__main__':
    rng=np.random.default_rng(26)
    for B,E in [(2,[(0,1)]),(4,[(0,1),(1,2),(2,3),(0,3)]),(7,[(i,j) for i in range(7) for j in range(i+1,7)])]:
        f=rng.random(5);f[-1]=0;f/=np.linalg.norm(f)
        exact=direct(B,E,f)
        form=analytic(np.arange(len(f),dtype=float),f,len(E)*2//B)
        print(B,exact,form,flush=True)
        assert np.max(abs(exact-form))<1e-10
    with open('acceleration.csv','x',newline='') as file:
        w=csv.writer(file)
        w.writerow('K z Vperbase A C rzero r085 r099 reverse099'.split())
        for K in [1,4,12,17,24,41,48,83,128,256,512,1024,2048,4096,8192,16384,65536,262144,1048576]:
            for z in (1,6):
                V,A,C=analytic(*packet(K),z)
                row=[K,z,V,A,C,C/A,(2*C-1.70*A)/V,(2*C-1.98*A)/V,(2*C+1.98*A)/V]
                w.writerow(row)
                if z==6:print(K,np.round(row[5:],6))
