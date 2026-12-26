"""Post-run spectral diagnostic in the mass inner product. The main trajectory is unchanged."""
from maximal import *
from scipy.linalg import eigh_tridiagonal
@njit(parallel=True)
def apply(x,y,a,w,m,v,prev):
    alpha=0.
    for i in prange(len(x)):
        t=0.
        for j in range(4):t+=w[i,j]*(x[i]-x[a[i,j]])
        y[i]=m[i]*t-prev*y[i]
        alpha+=x[i]*v[i]*y[i]
    return alpha
@njit(parallel=True)
def subtract(x,y,v,alpha):
    norm=0.
    for i in prange(len(x)):
        y[i]-=alpha*x[i];norm+=v[i]*y[i]**2
    return np.sqrt(norm)
@njit(parallel=True)
def normalize(x,r):
    for i in prange(len(x)):x[i]*=r
def bounds(g,x,field,counts):
    t=scale(1.05)
    norm=g.vol@(x*x)
    x=x/np.sqrt(norm);y=np.zeros_like(x)
    old=0.;a=[];b=[];intervals=[]
    for j in range(1,max(counts)+1):
        alpha=apply(x,y,g.adj,g.w,g.factor,g.vol,old)
        beta=subtract(x,y,g.vol,alpha);a.append(alpha)
        if j in counts:
            u,U=eigh_tridiagonal(a,b,lapack_driver='stev')
            p=U[0]**2*norm/(4*g.n**3)
            p*=u*t if field else t**-3
            assert u.min()>-1e-7
            # Polynomial quadrature is exact through degree 2n-2 with the extra factor u.
            # Sum strictly below the lower node, through the upper node inclusive.
            k=np.searchsorted(u,120.**2)
            assert 0<k<len(p)
            intervals.append([p[:k-1].sum(),p[:k+1].sum(),p.sum()])
        old=beta;b.append(beta);normalize(y,1/beta);x,y=y,x
    return np.array(intervals)
def inspect(g,z):
    counts=[96,192,384,576]
    a=bounds(g,z[0],True,counts);b=bounds(g,z[1],False,counts)
    H=sample(g,z,1.05,0.)['H']
    assert np.max(abs((a+b)[:,2]-H))<1e-8
    sm=json.loads((directory/'longer_20261226_134006_062298/pulsefixed1209.json').read_text())['spectrum']['smooth']
    result=dict(counts=counts,bounds=(a+b).tolist(),errors=((a+b)[:,:2]/sm-1).tolist())
    if g.mask.all():
        exact=bands(g,z)['smooth']
        result['fft']=exact
        assert np.all((a+b)[:,0]<=exact) and np.all((a+b)[:,1]>=exact)
    print(result,flush=True)
    return result
if __name__=='__main__':
    preset[0]=83
    c=np.array(json.loads((directory/'longer_20261226_134006_062298/coeff.json').read_text())['actual'])
    pulse.propagate=propagate;pulse.move=use(c)
    o=out('mixed')
    for rule in sys.argv[1:]:
        run(o,45,rule,1209,.055,tail=False,inspect=inspect)
