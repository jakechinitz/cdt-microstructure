"""Higher-persistence check after finding centering reduced the observed lag in the first surrogate."""
from diagnose import *
def main():
    obs=read(here/'observed.json')['fresh16171']
    d=obs['fit']
    K=40
    A,w,s=(d[k] for k in ('A','w','s0t'))
    C0=C*s**(4/3)
    idx=np.arange(K)
    nb=np.maximum(np.where(abs(idx-20)<math.pi*w/2,A*np.cos((idx-20)/w)**3,0.),5.)
    L=np.linalg.cholesky(np.linalg.inv(M.kinetic_hessian(nb,C0)+.008))
    def generate(weight,phi,seed):
        rng=np.random.default_rng(seed)
        slow=rng.standard_normal((500,K))
        slow[0]/=np.sqrt(1-phi**2)
        noise=np.sqrt(1-weight)*rng.standard_normal((500,K))+np.sqrt(weight*(1-phi**2))*lfilter([1.],[1.,-phi],slow,axis=0)
        Y=nb+noise@L.T
        P=Y[np.arange(500)[:,None],(idx+rng.integers(K,size=(500,1)))%K]
        return P
    goal=np.array([obs['lag'][k] for k in ('200','1000','2000','5000','10000')])
    def lags(y):return np.array([corr(y,t) for t in (1,5,10,25,50)])
    def evaluate(params):
        weight,tau=params
        return np.mean([lags(raw(generate(weight,np.exp(-1/tau),i),returnP=True)[-1]) for i in range(10)],0)
    params=[(weight,tau) for weight in (.75,.85,.95) for tau in (16,24,36,50)]
    loss=[np.linalg.norm(evaluate(p)-goal) for p in params]
    best=params[np.argmin(loss)]
    print('goal',goal,'chosen by residual autocorrelation',best,flush=True)
    scale=read(here/'synthetic.json')['(1.0, 0)']['multiplier']
    X=[]
    for i in range(200):
        P=generate(best[0],np.exp(-1/best[1]),i+20261229)
        t,_,m,j,y=raw(P,returnP=True)
        X.append([t['R']*scale,*lags(y),splitvar(y,4)[1],splitvar(y,10)[1],*bands(y)])
    X=np.array(X)
    exact=[]
    for i in range(200):
        t=raw(generate(best[0],np.exp(-1/best[1]),i+20261229))
        exact.append([X[i,0],t['R']*correction(t)])
    result=dict(profile_lags=goal,params=params,loss=loss,best=best,n=len(X),columns=['R','lag200','lag1k','lag2k','lag5k','lag10k','share25k','share10k','low','mid','high'],quantiles=np.quantile(X,[.025,.5,.975],axis=0),maxR=X[:,0].max(),corrected_checks=exact)
    print('exact R quantiles and max',summary(np.array(exact)[:,1]),max(x[1] for x in exact))
    save('slower_exact.json',result)
if __name__=='__main__':main()
