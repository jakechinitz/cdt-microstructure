from probe import *
import pandas as pd
import time
def saved():
    d=pd.read_csv(out.parent/'Bottlenecks across scales'/'sample.csv')
    return d[(d['target']==1)&(d['rank']==0)].groupby('branch').nth([0,4,9]).reset_index(drop=True)
def one(name,step,seed,v,x):
    xx,base,k,hi,faces,ij,nb,G=graph(v,x)
    n=len(x)
    e,c,small=exact(faces,ij,xx,nb)
    if name=='joined4':assert c==1 and small==n//2
    if name.startswith(('flat','regular','pinched')):assert c==0
    block=dict(name=name,step=step,n=n,K=int(base.max()+1),n41=int(np.sum((k==1)|(k==4))),empty=e,neck=c,maxside=small/n)
    ball,counts=radius(nb,np.random.default_rng(seed))
    results=[]
    for mode in (['graph'] if name.startswith('flat') else ['graph','metric']):
        rng=np.random.default_rng(seed+1)
        mass,W=(np.ones(n),G*.2) if mode=='graph' else weights(k,hi,ij,nb)
        S,rho=convert(W,mass)
        signals=low(S,rho,mass,base,rng)
        cuts,u=cutsearch(signals,base,mass,W)
        data=heat(S,rho,u,rng)
        results.append(dict(**block,mode=mode,rho=rho,**ball,**cuts,**data))
    return dict(rows=results,balls=counts)

if __name__=='__main__':
    controls=sys.argv[1]=='controls'
    start=time.time()
    if controls:it=((i,tag,0,v,x) for i,(tag,v,x) in enumerate(references()))
    else:it=((i,r.branch,int(r.step),*read(r.path)) for i,r in saved().iterrows() if i%int(sys.argv[3])==int(sys.argv[2]))
    for i,name,step,v,x in it:
        target=out/(('ref_' if controls else 'obs_')+str(i)+'.json')
        if target.exists():continue
        y=one(name,step,290000+i+100*int(controls),v,x)
        with target.open('x') as f:json.dump(y,f,default=lambda z:z.item())
        for r in y['rows']:
            print(i,name,r['mode'],r['n'],r['neck'],*(round(r[a],3) for a in ['ball','cross_area','cross_ac','ds16','ds32','ds64','ds128']),round(time.time()-start,2),flush=True)
