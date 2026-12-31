"""Supplementary checks, designed after viewing the first four frames."""
from observer_scores import *
def resid(y,k):
    # Remove observed mean in each stratum. Descriptive population SD.
    means=np.bincount(k,y)/np.maximum(1,np.bincount(k))
    return float((y-means[k]).std())
def extra():
    x=[];w=[]
    for tag in tags:
        for r in analyze.get(tag):
            f=Path(f"obs_{r['name']}_{r['t']}.npz")
            with np.load(f) as o:z=dict(o)
            assert z['hash']==r['hash']
            iden=dict(window=tag,web=r['name'],t=r['t'])
            meta,wts=geometry(z,384)
            for m in ['dual','level','arrows','alllower']:
                for sc in ['1%','10%']:
                    rad,y=y_at(z[m],z['n'],sc)
                    if y is None:continue
                    x.append(dict(iden,mode=m,scale=sc,total=y.std(),within_slab=resid(y,z['layer']),
                        within_type=resid(y,5*z['layer']+z['nb'])))
            for m in ['arrows','alllower']:
                for t in range(1,9):
                    u=z[m][:,t];log=np.log(u)
                    w.append(dict(iden,mode=m,step=t,frac=float(np.median(u)/z['n']),spread=log.std(),
                      **{k:float(a@log) for k,a in wts.items()}))
    analyze.output('obs_residual.csv',x);analyze.output('obs_steps.csv',w)
    for name in webs:
        print(name)
        for m in ['dual','arrows']:
            for sc in ['1%','10%']:
                ss=[r for r in x if (r['web'],r['mode'],r['scale'])==(name,m,sc)]
                print(m,sc,np.round(np.mean([[r['total'],r['within_slab'],r['within_type']] for r in ss],0),3))
        for t in [1,2,4,6,8]:
            ss=[r for r in w if (r['web'],r['mode'],r['step'])==(name,'arrows',t)]
            print(t,round(100*np.mean([r['frac'] for r in ss]),3),
                  np.round(np.exp(np.mean([[r[k] for k in wts] for r in ss],0)),3))
if __name__=='__main__':extra()
