"""Unique concave completion on the Euclidean positive definite domain.
Check Lorentzian signature separately. Drop all constants from logdet."""
from evaluate import *
def finish(g,mode='max',seed='bounded'):
    s=resolve(g,seed)[0];free=g['unit']<0
    pi=g['pi'][free[g['pi']].any(axis=1)]
    t=g['T']**2/9
    ref=gram((j-i)*(4-(j-i))/3+(j-i)**2/9)
    inv=np.linalg.inv(ref)
    def value(x):
        s[free]=x
        G=gram((s+t)[pi])
        try:
            chol=np.linalg.cholesky(G)
            val=-2*np.log(np.diagonal(chol,axis1=1,axis2=2)).sum()
            P=np.linalg.inv(G)
        except np.linalg.LinAlgError:
            lam,v=np.linalg.eigh(G)
            h=np.maximum(1.e-5,lam)
            val=np.sum(-np.log(h)+(h-lam)/h)
            P=(v/h[:,None,:])@v.transpose(0,2,1)
        if mode=='near':
            val+=np.sum(inv*G);P-=inv
        U=B@P@B.T
        grad=np.bincount(pi.ravel(),U[:,i,j].ravel(),minlength=len(s))
        return float(val),grad[free]
    res=minimize(value,s[free],method='L-BFGS-B',jac=True,bounds=[(0,None)]*int(sum(free)),options={'maxiter':120,'maxcor':15,'ftol':1.e-14,'gtol':1.e-7})
    v,grad=value(res.x)
    print('KKT',np.max(abs(np.where(res.x>1.e-8,grad,np.minimum(grad,0)))),res.nit,res.message,flush=True)
    return s,float(np.max(abs(np.where(res.x>1.e-8,grad,np.minimum(grad,0))))),int(res.nit)
if __name__=='__main__':
    for ix in map(int,sys.argv[1:]):
        n,spots,label=cases()[ix] if ix>=0 else (-ix,[o],str(-ix)+str(1-ix))
        g=geometry(n,spots,34 if n<6 else 38)
        for mode in ['near']:
            s,kkt,it=finish(g,mode)
            e,bad=check(g,s);print(label,mode,e,bad,s.max(),flush=True)
            z=dict(e=e.tolist(),bad=bad.tolist(),it=it,kkt=kkt,negative=int(sum(s<0)))
            if not any(bad):
                z.update(score(g,s));print('raw',z['raw'],flush=True)
            with (folder/datetime.now().strftime('near_'+label+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(z,f)
