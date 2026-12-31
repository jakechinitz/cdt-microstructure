"""Uncentered two-layer conditional pseudo-likelihood. Same files, no sampling moves."""
from diagnose import *
def control():
    # Last 100k of the historical A4, every 200 like the fresh pair.
    with (root/'alpha7_vm/runs/A4/profile.jsonl').open() as f:
        return np.array([json.loads(l)['prof'] for i,l in enumerate(f,1) if i>200000 and i%200==0])/2
def pairs0(P,cut):
    n,K=P.shape
    i,j=np.triu_indices(K,2)
    sel=j-i<K-1
    i,j=i[sel],j[sel]
    prev,nex=np.roll(P,1,axis=1),np.roll(P,-1,axis=1)
    mask=(prev+nex)/2>=cut
    t,k=np.where(mask[:,i]&mask[:,j])
    # fixed inclusion probability per pair, independent of conditional split.
    choose=np.random.default_rng(291226).random(len(t))<.25
    t,k=t[choose],k[choose]
    return t,i[k],j[k]
def features(P,cut,nq,kin):
    t,i,j=pairs0(P,cut)
    n,K=P.shape
    tot=P[t,i]+P[t,j]
    # Gauss-Legendre integration for split, holding the sum and every other layer fixed
    nodes,weights=np.polynomial.legendre.leggauss(nq)
    N=tot[:,None]/2+(tot[:,None]-10)*nodes[None,:]/2
    def f(x,y):
        def pair(l,u):
            a=P[t,(l-1)%K,None]
            b=P[t,(l+1)%K,None]
            if kin=='symmetric':return 2*((u-a)**2/(u+a)+(u-b)**2/(u+b))
            if kin=='forward':return (u-a)**2/a+(u-b)**2/u
            if kin=='backward':return (u-a)**2/u+(u-b)**2/b
        return np.stack([pair(i,x)+pair(j,y),np.cbrt(x)+np.cbrt(y),np.log(x*y)],axis=2)
    X=f(N,tot[:,None]-N)-f(P[t,i,None],P[t,j,None])
    return X,weights,t
def estimate(X,w,t,npar):
    X=X[:,:,:npar].copy()
    # numerical scaling only
    scale=np.array([.03,1.,1.])[:npar]
    X*=scale
    θ=np.array([1.,0.,0.])[:npar]
    for _ in range(80):
        logits=-(X@θ)
        p=np.exp(logits-logits.max(1,keepdims=True))*w
        p/=p.sum(1,keepdims=True)
        mean=np.einsum('ij,ijm->im',p,X)
        F=(p[:,:,None]*X).reshape(-1,npar).T@X.reshape(-1,npar)-mean.T@mean
        delta=np.linalg.solve(F,mean.sum(0))
        if abs(delta[0])>.6:delta*=.6/abs(delta[0])
        def objective(h):
            y=-(X@h)
            u=y.max(1)
            return (u+np.log(np.exp(y-u[:,None])@w)).sum()
        start=objective(θ)
        while objective(θ+delta)>start+1e-8:
            delta*=.5
        θ+=delta
        if np.linalg.norm(delta)<1e-7:break
    if np.linalg.norm(delta)>=1e-5: raise RuntimeError('fit did not converge')
    ses={}
    for blocks in [4,10,20]:
        sums=np.array([mean[t*blocks//500==k].sum(0) for k in range(blocks)])
        ses[str(blocks)]=np.std((sums@np.linalg.inv(F))[:,0],ddof=1)*math.sqrt(blocks)*scale[0]
    return dict(k1=θ[0]*scale[0],beta=(θ*scale).tolist(),se=ses,pairs=len(t))
def compare(P,kreq,cut,nq=96,kin='symmetric',extra=False):
    X,w,t=features(P,cut,nq,kin)
    d=estimate(X,w,t,2)
    d['conditional_ratio']=kreq/d['k1']
    if extra:
        try:d['with_log']=estimate(X,w,t,3)
        except (RuntimeError,np.linalg.LinAlgError):
            d['with_log']=dict(status='unresolved')
            return d
        d['with_log']['conditional_ratio']=kreq/d['with_log']['k1']
    return d
def main():
    data={}
    for key in [*orig.NAMES,'A4']:
        if key=='A4':
            P=control()
            q=read(here/'A4.json')['cadence200'][1]
            kreq=q['k1']*q['R']
        else:
            _,P,_,_=M.load(str(out/key/'profile.jsonl'),0,1)
            kreq=C*read(out/key/'match.json')['result']['corrected']['s0t']**(4/3)
        rows={}
        for cut,nq,kin in [(400,96,'symmetric'),(200,96,'symmetric'),(600,96,'symmetric'),
                           (400,160,'symmetric'),(400,96,'forward'),(400,96,'backward')]:
            d=compare(P,kreq,cut,nq,kin,cut==400 and kin=='symmetric' and nq==96)
            rows[str((cut,nq,kin))]=d
            print(key,cut,nq,kin,round(d['k1'],5),round(max(d['se'].values()),5),round(d['conditional_ratio'],3),d.get('with_log',{}).get('k1',''),flush=True)
        data[key]=rows
    save('conditional.json',data)
if __name__=='__main__':main()
