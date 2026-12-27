"""Entangled conditional-shell projection. Matrices built before propagation."""
import numpy as np,sys,csv
from pathlib import Path
from scipy.sparse import diags
from scipy.special import jv
from angles import c,alpha
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Integrated geometry'))
from dynamics import exact,build
K=48
sigma=K**(1/3)
def power(a,b):
    y=np.ones(1)
    for _ in range(b):y=np.convolve(y,a)
    return y
def interval(B,z,s,m,D):
    # k in [m-L,m+D]. Conditional weight unaffected by common exponential tilt.
    L=min(m,D);x=np.arange(-L,D+1);a=np.exp(-.25*(x/s)**2)
    a/=np.linalg.norm(a);p=a*a
    R=power(p,B-2)
    base=power(p,B)
    ix=B*L+np.arange(B)
    norm=np.sqrt(base[ix]*base[ix+1])
    u=a[:-1]*a[1:]
    v=u[:,None]*p
    minimum=np.minimum(x[:-1,None]+1,x[None,:])
    mn=np.bincount(np.add.outer(np.arange(len(u)),np.arange(len(p))).ravel(),weights=(v*minimum).ravel())
    constant=(np.convolve(np.convolve(u*(x[:-1]+1),p)+.5*z*mn,R)[ix]/norm)*B/(1+z*.5)
    slope=B*np.convolve(np.convolve(u,p),R)[ix]/norm
    # Kernel for admission of an occupancy bit.
    pos=p*(m+x>0)
    b=B*np.convolve(np.convolve(pos,p),R)[ix]/base[ix]
    e=B*z*.5*np.convolve(np.convolve(pos,pos),R)[ix]/base[ix]
    return constant,slope,b,e
def project(B,z,N,fac):
    D=int(np.ceil(12*sigma*fac))
    blocks=[interval(B,z,sigma*fac,m,D) for m in range(D+2)]
    w=[];b=[];e=[]
    for m in range(N//B+1):
        const,slope,u,v=blocks[min(m,D+1)]
        w.extend(const+m*slope);b.extend(u);e.extend(v)
    return np.array(w[:N]),np.array(b[:N+1]),np.array(e[:N+1])
def init(B,N):
    x=np.arange(100);p=np.exp(-.5*((x-K)/sigma)**2)
    prob=power(p/p.sum(),B)
    a=np.zeros(N+1);a[:min(len(prob),N+1)]=np.sqrt(prob[:N+1])
    return a/np.linalg.norm(a)
def propagation(w,d,Y,r):
    # Real recurrence, no rescaling of states after evolution.
    t=np.arange(0.,1.51 if r==.85 else 2.01,.25)
    rad=np.r_[0,w]+np.r_[w,0]
    lo=min(d-rad);hi=max(d+rad);s=.5001*(hi-lo);m=(lo+hi)*.5
    M=diags([w/s,(d-m)/s,w/s],[-1,0,1],format='csr')
    j=np.arange(int(t[-1]*s+16*np.cbrt(t[-1]*s)+40))
    coeff=2*jv(j[:,None],s*t)
    coeff[0]*=.5;coeff[2::4]*=-1;coeff[3::4]*=1;coeff[1::4]*=-1
    a=Y;b=M@a
    U=coeff[0,:,None]*a+1j*coeff[1,:,None]*b
    for i in range(2,len(j)):
        a,b=b,2*(M@b)-a
        q=U.imag if i%2 else U.real
        for k in range(1,len(t)):
            if abs(coeff[i,k])>1e-16:q[k]+=coeff[i,k]*b
    P=abs(U)**2
    err=max(abs(P.sum(1)-1))
    energy=(P@d)+2*(U[:,1:].conj()*U[:,:-1]).real@w
    assert err<1.e-8 and max(abs(energy-energy[0]))<1e-6
    return t,U
def initial_variance(B,z,r,w,d,Y):
    # Exact product input with connected two-site terms, no angular term.
    x=np.arange(101,dtype=float);a=np.exp(-.25*((x-K)/sigma)**2)
    p=a*a/(a@a);plus=np.r_[a[1:],0]/a;minus=np.r_[0,a[:-1]]/a
    h=1/(1+.5*z)
    f=-2*r*(x+1)+h*((x+1)*plus+x*minus)
    e=.5*h*(np.minimum(x[:,None]+1,x)*plus[:,None]+np.minimum(x[:,None],x)*minus[:,None])
    e=e+e.T
    b=e@p;E=p@b
    f1=f-p@f+z*(b-E)
    e2=e-b[:,None]-b[None,:]+E
    total=B*p@(f1*f1)+.5*z*B*(p@(e2**2)@p)
    g=diags([w,d,w],[-1,0,1])@Y
    assert abs(Y@g-B*(p@f+.5*z*E))<1e-8
    q=g-(g@Y)*Y
    projected=q@q
    assert projected<=total+1.e-7
    return total,projected
def pair(out):
    N=448;w,b,e=project(2,1,N,1.);a=init(2,N)
    n,x,y,A=build(N)
    # Shell vectors at all n, with Gaussian exponents centered on n/2.
    g=np.exp(-.125*((x-y)/sigma)**2)
    g/=np.sqrt(np.bincount(n,weights=g*g)[n])
    q=np.bincount(n,weights=g*(A@g))
    assert max(abs(q-np.r_[0,w]-np.r_[w,0]))<1.e-8
    for r in [.99,.85,1.]:
        d=-2*r*(2+np.arange(N+1));var=initial_variance(2,1,r,w,d,a)
        t,U=propagation(w,d,a,r);P=abs(U)**2
        T,X,Y,F,obs=exact(K,r,N,'amplitude')
        assert np.array_equal(T,t) and np.array_equal(x,X) and np.array_equal(y,Y)
        np.testing.assert_allclose(F[0],a[n]*g,atol=1.e-10)
        v=np.arange(N+1)+2;mean=P@v
        sd=np.sqrt(P@(v**2)-mean**2)
        for i,tm in enumerate(t):
            proj=np.bincount(n,weights=F[i].real*g)+1j*np.bincount(n,weights=F[i].imag*g)
            fidelity=abs(U[i].conj()@proj)**2
            mass=np.linalg.norm(proj)**2
            row=[r,tm,mean[i],sd[i],mean[i]/obs[i,0]-1,sd[i]/obs[i,1]-1,fidelity,mass,*var]
            out.writerow(row)
        print(row,flush=True)
def big(out):
    B=27
    for fac,N in [(1.,5400),(1.,6750),(.8,5400),(1.25,5400)]:
        n=np.arange(N+1);V=n+B
        w,b,e=project(B,6,N,fac);a=init(B,N)
        rem=-alpha*c*(3*(b-B)+e-3*B)
        for r in ([.99,.85,1.] if fac==1. else [.99,.85]):
            d=-2*r*V
            var=initial_variance(B,6,r,w,d,a) if fac==1. else ['','']
            for law in (['off','full','shape'] if fac==1. and N==5400 else ['off','full'] if fac==1. else ['off']):
                v=d+{'off':0,'full':rem-alpha*(2*np.pi+3*c)*n,'shape':rem}[law]
                t,U=propagation(w,v,a,r);P=abs(U)**2
                for tm,p in zip(t,P):
                    mean=p@V
                    row=[fac,N,r,law,tm,mean,mean/(B*(K+1)),np.sqrt(p@((V-mean)**2)),p[-100:].sum(),p@(B-b),p@abs(rem),*var]
                    out.writerow(row)
                print(fac,N,r,law,round(row[6],7),row[8],flush=True)
if __name__=='__main__':
    with open('projected_pair.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('r t V sd meanerr sderr fidelity mass variance projected_variance'.split())
        pair(w)
    with open('populated.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('width cap r law t V ratio sd edge empty mean_abs_shape variance projected_variance'.split())
        big(w)
