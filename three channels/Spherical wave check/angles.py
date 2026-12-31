"""Independent weak metric inputs on a flat, oblique triangulation of R^4."""
from curvature import *
from collections import defaultdict
from itertools import permutations,combinations
steps=np.eye(4,dtype=int)
chains=np.array([np.vstack([np.zeros(4,int),steps[list(o)].cumsum(0)]) for o in permutations(range(4))])
def vertices(s):
    return tuple(map(tuple,s))
@lru_cache(None)
def incident(face):
    z=np.array(face)
    paths=chains[:,None,:,:]-chains[:,:,None,:]+z[0]
    mask=(paths[:,:,:,None,:]==z[None,None,None,:,:]).all(-1).any(2).all(-1)
    return [vertices(p) for p in paths[mask]]
def stencil():
    first=vertices(chains[0]);bag=[first];seen=set();tri=[]
    for i in range(3):
        hits=Counter();nxt=[]
        for s in bag:
            hits.update(combinations(s,3))
            if i==2:continue
            for wall in combinations(s,4):
                both=incident(wall)
                assert len(both)==2 and s in both
                nxt.extend(p for p in both if p!=s)
        tri.extend(k for k,n in hits.items() if k not in seen and n==1)
        seen.update(hits)
        bag=nxt
    return tri
def build(r):
    C=np.linalg.cholesky(np.eye(4)*(1-r)+r)
    O=np.linalg.qr(C.sum(0)[:,None],mode='complete')[0]
    if (C@O)[0,0]<0:O[:,0]*=-1
    U=C@O
    assert np.allclose(U@U.T,np.eye(4)*(1-r)+r)
    p=chains[0].mean(0)
    tri=stencil()
    idx=[];simp=[]
    for i,h in enumerate(tri):
        for s in incident(h):
            idx.append(i);simp.append(h+tuple(x for x in s if x not in h))
    x=(np.array(simp)-p)@U
    Y=(np.array(tri)-p)@U
    a=unit(Y[:,1]-Y[:,0]);b=Y[:,2]-Y[:,0];b=unit(b-dot(a,b)[:,None]*a)
    N,H=design(a,b)
    return x,np.eye(len(tri))[idx].T,np.c_[N,H]
def gram(sq):
    return (sq[:,1:,0,None]+sq[:,None,0,1:]-sq[:,1:,1:])/2
def ang(G):
    W=np.linalg.inv(G)
    scale=np.sqrt(W[:,2,2]*W[:,3,3])
    c=-W[:,2,3]/scale
    return np.arccos(c),W,c,scale
def op(x,F):
    d=x[:,:,None,:]-x[:,None,:,:]
    S=(d*d).sum(-1)
    G=gram(S);phi,W,c,scale=ang(G)
    flat=np.max(abs(2*np.pi-F@phi))
    assert flat<1e-8
    def apply(ds):
        dW=-W@gram(ds)@W
        dc=-dW[:,2,3]/scale-c*.5*(dW[:,2,2]/W[:,2,2]+dW[:,3,3]/W[:,3,3])
        return F@(dc/np.sqrt(1-c*c))
    a=x[:,:,None,:];b=x[:,None,:,:]
    e=(a[...,0,None]*b[...,1:]-b[...,0,None]*a[...,1:]).reshape(-1,3)
    m=np.cross(a[...,1:],b[...,1:]).reshape(-1,3)
    D=np.c_[bilinear(e,S0,e),bilinear(m,S0,m),2*bilinear(e,anti,m),2*bilinear(e,Q,m)]
    ds=-D.reshape(*S.shape,20)/3
    J=np.stack([apply(q) for q in ds.transpose(3,0,1,2)],axis=1)
    q=ds@np.random.default_rng(231).normal(size=20)
    eps=2e-6
    diff=F@(ang(gram(S-eps*q))[0]-ang(gram(S+eps*q))[0])/(2*eps)
    err=max(abs(apply(q)-diff))
    assert err<1e-7
    return J,apply,flat,err
S0=S
def waves(x,apply,read):
    u=np.array([1.,0.,0.,-1.])
    z=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,0.]])
    d=x[:,:,None,:]-x[:,None,:,:];mid=(x[:,:,None,:]+x[:,None,:,:])/2
    out=[]
    for k in (.4,.2,.1,.05):
        phase=np.cos(k*(mid@u))*np.sinc(k*(d@u)/(2*np.pi))
        e=[]
        for h in (la.block_diag(0.,Q[0]),la.block_diag(0.,Q[2]),np.eye(4)):
            predicted=read@apply(phase*((d@h)*d).sum(-1))/(k*k/2)
            B=(predicted@Q.reshape(5,-1)).reshape(3,3)
            target=h[1:,1:]@z
            target=(target+target.T)*.5
            e.append(float(la.norm(B-target)))
        out.append(dict(k=k,plus=e[0],cross=e[1],conformal=e[2],worst=max(e)))
    return out
def run(r):
    x,F,A=build(r)
    J,apply,flat,err=op(x,F)
    scalar=np.zeros(20);scalar[[5,11]]=np.sqrt(3)
    scale=J@scalar
    assert np.allclose(A@scalar,1)
    res=dict(r=r,hinges=len(A),flat=flat,difference=err,scale=np.percentile(scale,[0,50,100]),
             angle_mismatch=la.norm(J-A*scale[:,None])/la.norm(J))
    for name,model in [('plane',A*scale[:,None]),('jacobian',J)]:
        N,H=model[:,:15],model[:,15:]
        D=H-N@np.linalg.lstsq(N,H,rcond=1e-10)[0]
        s=la.svdvals(D);k=int((s>1e-9).sum())
        read=np.linalg.pinv(D,rcond=1e-10)
        target=read@J
        leak=np.max(abs(target[:,:15]));bias=np.max(abs(target[:,15:]-np.eye(5)))
        z=waves(x,apply,read);m=np.array([row['worst'] for row in z])
        res[name]=dict(rank=k,singular=s,condition=s[0]/s[-1],leak=leak,bias=bias,waves=z,
            constant_ok=bool(k==5 and max(leak,bias)<1e-7),
            wave_ok=bool(np.all(np.diff(m)<0) and m[-1]<.05))
    return res
if __name__=='__main__':
    job=guard.limit()
    result=[run(r) for r in (-.1,-.2)]
    for z in result:print(z['r'],z['hinges'],z['flat'],z['difference'],z['angle_mismatch'],[(k,z[k]['rank'],z[k]['bias'],z[k]['leak'],[x['worst'] for x in z[k]['waves']]) for k in ('plane','jacobian')])
    put(here/'angles.json',result)
