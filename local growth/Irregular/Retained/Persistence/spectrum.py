from four import *
from scipy.fft import fftn
@njit
def order(parent,sub,n,fine,B):
    N=len(parent)
    ix=np.empty(N,np.int32)
    for j in range(N):
        p=parent[j]
        if not fine:ix[j]=j
        else:
            a=(3*(p//(n*n))+B[sub[j],0])%(3*n)
            b=(3*((p//n)%n)+B[sub[j],1])%(3*n)
            c=(3*(p%n)+B[sub[j],2])%(3*n)
            ix[(a*3*n+b)*3*n+c]=j
    return ix
def bands(g,z):
    if g.mask.any() and not g.mask.all():return None
    exact=sample(g,z,1.05,0.)
    fine=g.mask.all()
    n=g.n*(3 if fine else 1)
    idx=[order(g.parent,g.sub,g.n,fine,X) for X in [A,B]]
    assert g.N==n**3
    for j in range(2):assert np.array_equal(np.sort(idx[j]),np.arange(n**3))
    for j in range(4):
        target=idx[0] if j==0 else np.roll(idx[0].reshape((n,)*3),-1,axis=j-1).ravel()
        assert np.array_equal(g.adj[g.N+idx[1],j],target)
    a=scale(1.05)
    e=np.exp(2j*np.pi*np.arange(n)/n)
    b=1+e[:,None,None]+e[None,:,None]+e[None,None,:]
    mag=np.abs(b)
    rot=b.conjugate()/mag
    rate=4*(n/L)**2
    lo=rate*(4-mag)
    hi=rate*(4+mag)
    del mag,b
    band=lo<120**2
    assert hi.min()>120**2
    res=dict(smooth=0.,fast=0.,optical=0.)
    for j,x in enumerate(z):
        u,v=[fftn(x[idx[i]+i*g.N].reshape((n,)*3),norm='ortho') for i in [0,1]]
        v*=rot
        unit=1/(8*n**3)
        low=abs(u+v)**2*unit
        high=abs(u-v)**2*unit
        del u,v
        if j==0:
            low*=a*lo;high*=a*hi
        else:low/=a**3;high/=a**3
        res['smooth']+=low[band].sum()
        res['fast']+=low[~band].sum()+high.sum()
        res['optical']+=high.sum()
        del low,high
    res['sum_check']=abs((res['smooth']+res['fast'])/exact['H']-1)
    assert res['sum_check']<1.e-9
    print('spectrum',res,flush=True);return res
if __name__=='__main__':
    o=out('holdout')
    pulse.steps[0]=92
    for spec in sys.argv[1:]:
        tag,r=spec.split(',')
        pulse.move=control if tag=='stationary' else (original if tag=='raw' else four)
        run(o,45,r,1207,.055,tail=False,name=tag,inspect=bands)
