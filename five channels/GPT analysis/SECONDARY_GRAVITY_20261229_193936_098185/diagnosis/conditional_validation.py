"""Validation at observed covariates. Generate conditional splits from an integer grid, fit with quadrature."""
from conditional_checked import *
def main():
    _,P,_,_=M.load(str(out/'fresh16171'/'profile.jsonl'),0,1)
    t,i,j=pairs0(P,400)
    K=P.shape[1]
    X,w,g=features(P,400,96,'symmetric')
    assert np.array_equal(g,t)
    rng=np.random.default_rng(425251)
    results={}
    for a in [.033031707168157766,.018584729480708877]:
        b=.8
        offsets=[]
        for h in range(0,len(t),128):
            sl=slice(h,h+128)
            T,I,J=t[sl],i[sl],j[sl]
            def cost(L,u):
                x=P[T,(L-1)%K,None]
                y=P[T,(L+1)%K,None]
                return 2*((u-x)**2/(u+x)+(u-y)**2/(u+y))
            U=P[T,I,None]
            V=P[T,J,None]
            total=U+V
            grid=np.arange(5,total.max()-4)[None,:]
            A=np.minimum(grid,total-5)
            B=total-A
            f=cost(I,A)+cost(J,B)-cost(I,U)-cost(J,V)
            m=np.cbrt(A)+np.cbrt(B)-np.cbrt(U)-np.cbrt(V)
            logits=np.where(grid<=total-5,-a*f-b*m,-np.inf)
            cdf=np.cumsum(np.exp(logits-logits.max(1,keepdims=True)),axis=1)
            v=rng.random(len(T))*cdf[:,-1]
            k=(cdf<v[:,None]).sum(1)
            offsets.extend(np.stack([f[np.arange(len(T)),k],m[np.arange(len(T)),k]],1))
        est=estimate(X[:,:,:2]-np.asarray(offsets)[:,None,:],w,t,2)
        print(a,est)
        results[str(a)]=est
    save('conditional_validation.json',results)
if __name__=='__main__':main()
