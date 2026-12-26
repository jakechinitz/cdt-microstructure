from counts import *
from scipy.sparse.linalg import cg,LinearOperator
from numba import njit,set_num_threads,prange
set_num_threads(3)
F=(np.ones((3,3))-np.eye(3))/np.sqrt(2)
@njit(parallel=True)
def L(G,x):
    y=np.empty_like(x)
    for i in prange(len(G)):
        a=4*x[i]
        for j in range(4):a-=x[G[i,j]]
        y[i]=a
    return y
@njit
def distances(G,s):
    q=np.empty(len(G),np.int32);q[0]=s;d=np.full(len(G),-1,np.int32);d[s]=0
    lo=0;hi=1
    while lo<hi:
        a=q[lo];lo+=1
        for j in range(4):
            b=G[a,j]
            if d[b]<0:d[b]=d[a]+1;q[hi]=b;hi+=1
    assert hi==len(G)
    return d.mean()
def probe(k,rng):
    w,off,N=layout(k);G=both(mesh(k))
    m=len(k);assert m>=4
    # Walk lengths beginning at independently selected sites.
    hops=[distances(G,i) for i in rng.integers(0,2*N,16)]
    x=pos(k);J=G[N:];R=G[:N]-N
    length=N**(1/3);energy=np.zeros((3,3))
    D=LinearOperator((len(G),)*2,lambda v:L(G,v),dtype=np.float64)
    Y=np.empty((len(G),3));iters=[]
    for j in range(3):
        dx=x[J,j]-x[N:,None,j]
        assert abs(dx).min()>=0
        dx-=np.rint(dx)
        assert abs(dx).max()<.5
        src=np.r_[-np.bincount(J.ravel(),weights=dx.ravel(),minlength=N),dx.sum(1)]
        calls=[]
        y,status=cg(D,src-src.mean(),rtol=2.e-7,atol=1.e-9,maxiter=1500,callback=lambda v:calls.append(1))
        assert status==0
        iters.append(len(calls));Y[:,j]=y
    for j in range(4):
        s=J[:,j]
        dx=x[s]-x[N:];dx-=np.rint(dx)
        dr=(dx+Y[s]-Y[N:])@F.T
        energy+=dr.T@dr
    return dict(sites=len(G),hops=np.mean(hops),hops_sd=np.std(hops),iters=iters,
        tensor=np.linalg.eigvalsh(energy*2/length).tolist(),size=length)
if __name__=='__main__':
    o=dest('transport')
    rng=np.random.default_rng(293)
    for k0,steps in [(1,[0,75,125,175,200,225]),(2,[0,50,100,125,150])]:
        d,z=run(4,k0,T=2.25)
        rows=[]
        for i in steps:
            r=probe(z[i],rng);r['t']=i*.01;rows.append(r)
            r['scale']=r['size']/rows[0]['size']
            r['distance_scale']=r['hops']/rows[0]['hops']
            print(k0,i,r,flush=True);save(o/f'b{k0}t{i}.json',r)
