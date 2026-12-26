"""Control the influence of omitted shells on the return to the bare graph."""
import numpy as np,sys,csv
from scipy.special import roots_legendre,jv, gammaln
from scipy.sparse import load_npz,diags
def estimate(tag,N,q,times,name):
    z=np.load(tag+'.npz')
    m=z['levels'][:N+1].sum(); top=z['levels'][N];B=z['X'].shape[1];n=z['n'][:m];D=z['D'][:m]
    h=1/(1+z['nb'].shape[1]/2)
    A=load_npz(tag+'_A.npz')[:m,:m].tocsr()
    H=-A+diags(q*n)
    lo=min(q*n-D); hi=max(q*n+D)
    scale=(hi-lo)*.501;center=(hi+lo)/2
    W=(H-center*diags(np.ones(m)))/scale
    # Time polynomial of the top shell from real Chebyshev vectors. Bound each
    # omitted Bessel coefficient by (x/2)^j/j!, uniformly over all times.
    rad=scale*max(times)
    order=int(1.4*rad+52)
    tail=2*np.exp((order+1)*np.log(rad/2)-gammaln(order+2))/(1-rad/(2*(order+2)))
    assert tail<1.e-14
    P=np.empty((order+1,top))
    prev=np.zeros(m);prev[0]=1.;curr=W@prev
    c=np.empty(order+1)
    for j in range(order+1):
        if j>=2:prev,curr=curr,2*(W@curr)-prev
        b=curr if j>0 else prev
        P[j]=b[-top:];c[j]=b[0]
        assert abs(b@b)<1.00000005
    # Compress shell without a loss of information in exact arithmetic.
    gram=P@P.T
    C2=(N+B*h)*(N+1)
    with open(name+'.csv','x',newline='') as f:
        writer=csv.writer(f);writer.writerow('N time top_integral weighted_integral norm_bound survivalN amplitude_bound lower upper besseltail order'.split())
        for t in times:
            # Gauss rule exact for (t-s)||Taylor_{order}(psi(s))||^2.
            # Expand around t/2 in the centered frame. Sup vector remainder:
            taylor=np.exp((order+1)*np.log(scale*t/2)-gammaln(order+2))
            assert taylor<1.e-14
            x,w=roots_legendre(order+1);s=(1+x)*(t/2)
            a=np.arange(order+1)
            coeff=jv(a[None,:],s[:,None]*scale)
            coeff[:,1:]*=2.; coeff[:,(a%4==1)|(a%4==2)]*=-1
            p=np.zeros(len(x))
            for j in range(2):
                part=coeff[:,j::2]
                p+=np.sum((part@gram[j::2,j::2])*part,axis=1)
            assert min(p)>-1e-12
            p=np.maximum(p,0)
            cushion=2*tail+tail**2+2*(2*taylor+taylor**2)+1.e-11
            integral=(w@p)*t/2+t*cushion
            weighted=w@((t-s)*p)*t/2+t*t*cushion/2
            b=jv(a,scale*t);b[1:]*=2.
            vacuum=abs(((-1j)**a*b)@c)**2
            bound=C2*weighted
            norm=np.sqrt(C2*t*integral)
            low=max(0,np.sqrt(vacuum)-bound)**2
            high=min(1,np.sqrt(vacuum)+bound)**2
            print(N,t,'p',vacuum,'tail integral',integral,'bound',bound,'range',low,high,flush=True)
            writer.writerow([N,t,integral,weighted,norm,vacuum,bound,low,high,tail,order])
if __name__=='__main__':
    estimate('skew18',18,-1.98,[2.375,2.5,4.875,5,7.5],'bound14')
    estimate('box3_10',10,-1.98,[1.,1.5,2.25,3.5,4.75,5.],'bound27')
