"""Use a bounded number of two-port translations for the metric operator."""
import model as m
import evolve as e
import math
from model import *
@lru_cache(None)
def stencil(n,k):
    # Eighth-order centered differences along actual port walks.
    P=graph(n);q=n**3
    a=b=np.arange(q);idx=np.indices((n,n,n))[k].ravel()
    mat=np.zeros((n,n))
    for h in range(1,5):
        a=P[P[a,0],k+1];b=P[P[b,k+1],0]
        w=(-1)**(h+1)*math.comb(8,4-h)/(h*math.comb(8,4))
        assert np.array_equal(idx[a],(idx+h)%n) and np.array_equal(idx[b],(idx-h)%n)
        mat[idx,idx[a]]=w
        mat[idx,idx[b]]=-w
    assert np.allclose(mat,-mat.T) and np.allclose(mat.sum(1),0)
    return mat
def bounded(f,k,length):
    n=len(f)
    X=f.reshape((-1,n,int(np.prod(f.shape[k+1:]))))
    return ((stencil(n,k)*(n/length))@X).reshape(f.shape)
def use(op):
    old.metric.D=old.fr.D=e.deriv=op
def check_local():
    use(bounded)
    original=m.newdir
    m.newdir=lambda tag:original('localgate')
    qualify()
    m.newdir=original
def run(n,p,vac,d,u):
    assert list(home.glob('localgate_*/pass.json'))
    use(bounded)
    outputs=[]
    def create(tag):
        out=newdir('local');outputs.append(out);return out
    e.newdir=create
    e.run(n,p,vac,d/1000,u/1000)
    out=outputs[-1]
    use(deriv)
    with np.load(out/'final.npz') as f:z=f['state']
    ref=Control(L).readings(z[:2],vac)
    print('spectral check',ref['energy'],ref['momentum'],ref['curvature_peak'],flush=True)
    save(out/'spectral.json',ref)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='test':check_local()
        else:run(*map(int,arg.split(',')))
