"""Four-port spatial sections of a rank-five bit history. Poles by solid angle."""
import numpy as np,csv
from math import comb,pi
from itertools import combinations,islice
from scipy.stats import binom
from scipy.special import roots_legendre
from scipy.optimize import minimize_scalar
def counts(m,seed,mesh=False):
    d=np.random.default_rng(453019+seed).normal(size=(m,5))
    d*=np.sign(d[:,:1])
    d/=np.linalg.norm(d,axis=1)[:,None]
    it=combinations(range(m),4);H=np.zeros(m-3,dtype=np.int64);faces=[]
    while True:
        a=np.array(list(islice(it,8192)))
        if len(a)==0:break
        x=d[a]
        n=np.column_stack([(-1)**i*np.linalg.det(np.delete(x,i,axis=2)) for i in range(5)])
        n/=np.linalg.norm(n,axis=1)[:,None]
        signs=n@d.T
        signs[np.arange(len(a))[:,None],a]=1
        assert abs(signs).min()>1e-12
        b=signs<0
        H+=np.bincount(b.sum(1),minlength=m-3)
        if mesh:
            for I,y in zip(a.tolist(),b):
                free=sum(1<<i for i in I)
                base=sum(1<<int(i) for i in np.where(y)[0])
                faces.extend([(I,base),(I,(1<<m)-1-base-free)])
    return np.convolve(H+H[::-1],[24,72,72,24]),faces
def expected(m):
    s,w=roots_legendre(max(m,100));p=(s+1)/2
    y=((3*pi/8*w*np.sin(pi*p)**3) @ binom.pmf(np.arange(m-3)[None,:],m-4,p[:,None]))
    return np.convolve(y,[1,3,3,1])/8
def compare(y):
    m=len(y);t=(np.arange(m)+.5)/m
    y=y/y.sum()
    def err(x):
        return np.linalg.norm(x/x.sum()-y)/np.linalg.norm(y)
    gauss=minimize_scalar(lambda w:err(np.exp(-.5*((t-.5)/w)**2)),bounds=(.01,1),method='bounded').fun
    return err(np.sin(pi*t)**3),gauss,err(expected(m))
def cyclic(m):
    # For the standard moment curve a supporting polynomial vanishes at four chosen indices.
    # Two negative gaps inside, three positive outside.
    h=np.arange(m-3)
    f=(h+1)*(m-3-h)*(m-2-h)//2
    assert sum(f)==comb(m,4)
    return np.convolve(f+f[::-1],[24,72,72,24])
if __name__=='__main__':
    with open('bridge.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m samples total width peak mean_cos mean_gauss mean_finite single_cos single_gauss beat_gauss expected_error cyclic_error'.split())
        for m,r in [(10,300),(14,240),(20,160),(28,80),(36,40),(48,16)]:
            z=np.array([counts(m,i+1000*m)[0] for i in range(r)])
            assert (z.sum(1)==384*comb(m,4)).all()
            p=z.mean(0);ind=np.array([compare(y)[:2] for y in z])
            h=[m,r,p.sum(),p.sum()**2/(p@p),max(p),*compare(p),*ind.mean(0),(ind[:,0]<ind[:,1]).mean(),compare(expected(m))[0],compare(cyclic(m))[0]]
            print(np.round(h,4),flush=True);w.writerow(h)
    with open('bridge_limit.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m total width peak expected_error cyclic_error'.split())
        for m in (12,24,48,96,192,384,768):
            p=expected(m);N=384*comb(m,4)
            w.writerow([m,N,1/(p@p),p.max()*N,compare(p)[0],compare(cyclic(m))[0]])
