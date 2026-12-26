from ball import *
from scipy.optimize import least_squares
def prepare(m):
    q=m.q;ids=m.ids[-15:]
    inner=np.where(m.edges[:,1]>=m.orig)[0]
    us=m.edges[inner];both=us[:,0]>=m.orig
    long=q[inner]>q.max()*.99
    j=2*both.astype(int)+long.astype(int)
    # parent tetrahedron geometry is the same for each copy
    g=gram(q[ids]);G=np.linalg.inv(g)
    base=np.sqrt(q.max())
    assert np.max(abs(g-g[0]))<1.e-10
    # all four old vertices equivalent, as are all four new. Derive their
    # integrated target curvatures in units of V(parent)/4.
    U=N@np.linalg.inv(gram(q[m.ids]))@N.T
    i,l=np.array([list(set(range(4))-set(e)) for e in pairs]).T
    d=2*np.pi-np.bincount(m.ids.ravel(),np.arccos(-U[:,i,l]/np.sqrt(U[:,i,i]*U[:,l,l])).ravel())
    R=np.bincount(m.edges.ravel(),np.repeat(d*np.sqrt(q),2))/2
    target=R/(np.sqrt(np.linalg.det(g[0]))/24) # det(g)^.5/6 is the 3-volume
    n=(m.t[-15:]>=m.orig).sum(axis=1)
    T=np.array([target[0],target[-1]])
    def setup(x):
        p=2*q.copy();p[inner]*=x[j]
        B=(G@gram(p[ids]))/2
        tr=np.trace(B,axis1=1,axis2=2)
        K=(np.trace(B@B,axis1=1,axis2=2)-tr*tr)/2+3
        need=np.array([(4-n)@K,n@K])/4
        return p,tr/3,(need-T)*base**2
    return setup
def find(m):
    f=prepare(m)
    # two internal log rates. Try low and high seeds for two symmetry classes.
    for mode in (0,1,2,3):
        def x(y):
            a,b=y
            return [[a,a,b,b],[a,b,a,b],[a,b,b,a],[a,b,1.,1.]][mode]
        candidates=[]
        for seed in product([-20.,1.,20.],repeat=2):
            fit=least_squares(lambda p:f(np.array(x(p)))[2],seed,max_nfev=180,gtol=1e-12,ftol=1e-13,xtol=1e-13)
            y=x(fit.x);p,h,res=f(np.array(y))
            if max(abs(res))<1.e-7:
                candidates.append((min(h),max(h),max(abs(fit.x)),y))
        print(mode, min(candidates,key=lambda a:a[2]) if candidates else 'no root',flush=True)
    def objective(x):
        p,h,z=f(x)
        return np.r_[z,np.minimum(h,0)]
    rng=np.random.default_rng(129)
    best=None
    for seed in rng.normal(0,15,(20,4)):
        fit=least_squares(objective,seed,max_nfev=350,gtol=1e-12,ftol=1e-13,xtol=1e-13)
        if best is None or fit.cost<best.cost:best=fit
    print('expanding',best.x, f(best.x)[1:],best.cost)
if __name__=='__main__':find(Mesh(4,'copy',.25))
