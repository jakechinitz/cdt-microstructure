from diagnose import *
def sims():
    z=read(here/'observed.json')['fresh16171']
    observed=z['fit']
    rng=np.random.default_rng(312912)
    K=40
    A,w,s=(observed[k] for k in ('A','w','s0t'))
    idx=np.arange(K)
    nb=np.maximum(np.where(abs(idx-20)<math.pi*w/2,A*np.cos((idx-20)/w)**3,0.),5.)
    j=pairs(K,w,20.)
    result={}
    for target in [1.,1.66]:
        k=C*s**(4/3)/target
        H=M.kinetic_hessian(nb,k)+.008
        L=np.linalg.cholesky(np.linalg.inv(H))
        V=L@L.T
        var=np.array([V[i+1,i+1]-2*V[i+1,i]*nb[i+1]/nb[i]+V[i,i]*(nb[i+1]/nb[i])**2 for i in j])
        known=k/np.average(.5*nb[j]/var,weights=nb[j])*target
        # Determine typical correction under the same synthetic model before running replicas.
        X=M.synthetic(K,A,w,k,.001,20000,rng)
        baseline=raw(X)
        scale=correction(baseline)
        print('target',target,'known',known,'raw iid large',baseline['R'],'corrected',scale*baseline['R'],flush=True)
        for weight in [0,.58]:
            phi=np.exp(-1/20)
            results=[]
            for rep in range(180):
                noise=rng.standard_normal((500,K))
                if weight:
                    slow=rng.standard_normal((500,K))
                    slow[0]/=np.sqrt(1-phi**2)
                    noise=np.sqrt(1-weight)*noise+np.sqrt(weight*(1-phi**2))*lfilter([1.],[1.,-phi],slow,axis=0)
                Y=nb+noise@L.T
                P=Y[np.arange(500)[:,None],(idx+rng.integers(K,size=(500,1)))%K]
                fit0,_,m,q,y=raw(P,returnP=True)
                exact=fit0['R']*correction(fit0) if rep<5 else None
                parts=splitvar(y,4)[1]
                band=bands(y)
                results.append(dict(R=fit0['R']*scale,R_raw=fit0['R'],w=fit0['w'],R_exact=exact,
                    between25=parts,between10=splitvar(y,10)[1],lag=corr(y,1),lag25=corr(y,25),
                    adj_corr=np.corrcoef(y[:,:-1].ravel(),y[:,1:].ravel())[0,1],
                    low=band[0],mid=band[1],high=band[2],above=fit0['R']*scale>=1.66015996))
            t=dict(input=target,k1=k,slow_fraction=weight,known_centre_infinite=known,
                large_raw=baseline['R'],large_corrected=baseline['R']*scale,multiplier=scale,
                n=len(results),at_least_obs=int(sum(x['above'] for x in results)),
                exact5=[(x['R'],x['R_exact']) for x in results[:5]],
                summaries={a:summary([x[a] for x in results]) for a in results[0] if a not in ('above','R_exact')})
            result[str((target,weight))]=t
            print(weight,t['summaries']['R'],t['at_least_obs'],flush=True)
    save('synthetic.json',result)
def a4():
    p=root/'alpha7_vm/runs/A4/profile.jsonl'
    frame=[]
    with p.open() as f:
        for i,l in enumerate(f,1):
            if i<=100000:continue
            r=json.loads(l)
            assert r['sw']==170000+i
            frame.append(r['prof'])
    P=np.array(frame,dtype=float)/2
    assert P.shape==(200000,80)
    z=raw(P)
    z['corrected']=z['R']*correction(z,80)
    z['cadence200']=[raw(x[199::200]) for x in np.split(P,2)]
    for q in z['cadence200']:q['corrected']=q['R']*correction(q,80)
    print('A4',z,flush=True)
    save('A4.json',z)
if __name__=='__main__':
    sims()
    a4()
