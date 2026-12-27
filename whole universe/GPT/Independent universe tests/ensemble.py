"""Batch analysis. JSONL rows {chain,step,simplices,timelike}. One exact N4 per group.
Inputs should already be equilibrated. Uses one common radius per N4. A screening tool.
"""
from shape import probe
from collections import defaultdict,Counter
import json,math,sys
import numpy as np
from scipy.stats import norm,rankdata
from scipy.signal import correlate

def mixing(y):
    # Equal-length chains. Rank-normalized split Rhat, folded version, bulk ESS.
    x=np.asarray(y,float);n=x.shape[1]//2
    if x.shape[0]<2 or n<4:return None
    x=np.concatenate((x[:,:n],x[:,-n:]))
    if np.ptp(x)==0:return dict(constant=True)
    def stats(w):
        z=norm.ppf((rankdata(w).reshape(w.shape)-.375)/(w.size+.25))
        a=z-z.mean(1,keepdims=True)
        ac=np.array([correlate(b,b,mode='full',method='fft')[n-1:]/n for b in a]).mean(0)
        within=z.var(1,ddof=1).mean()
        pooled=within*(1-1/n)+z.mean(1).var(ddof=1)
        if pooled==0:return 1.,float(w.size)
        rho=1-(within-ac)/pooled;rho[0]=1.
        pairs=rho[:2*(n//2)].reshape(-1,2).sum(1)
        t=2*np.maximum(0,np.minimum.accumulate(pairs)).sum()-1
        return float(np.sqrt(pooled/within)) if within>0 else 1e99,float(w.size/max(1,t))
    r,e=stats(x);rf,_=stats(abs(x-np.median(x)))
    return dict(rhat=max(r,rf),bulk_ess=e)
def analyze(data):
    # input consists of already stored records. Each shape is rescored using the
    # scale estimated from independent training origins (identical seed per pass).
    blocks=defaultdict(list)
    for i,row in enumerate(data):
        K=row['simplices']
        z,_=probe(K,seed=7711+i)
        blocks[len(K)].append((i,row,z['R']))
    result=[]
    for n,rows in sorted(blocks.items()):
        R=float(np.median([z[2] for z in rows]))
        profiles=[];chains=defaultdict(list);d=[]
        for i,row,_ in rows:
            K=row['simplices'];z,p=probe(K,seed=7711+i,frozen_R=R)
            profiles.append(p)
            counts=Counter(v for s in K for v in s)
            t=[len(counts),max(counts.values())/n,z['median'],z['gram'],z['cdf']]
            chains[str(row['chain'])].append((row['step'],t));d.append(z)
        a=np.array(profiles);means=a.mean(1)
        cov=np.cov(means,rowvar=False) if len(means)>1 else None
        within=np.mean([np.cov(t,rowvar=False) for t in a],0)
        # Separate estimate of origin sampling noise, conditional on this scale.
        rem=cov-within/a.shape[1]*(n-a.shape[1])/n if cov is not None else None
        L=min(map(len,chains.values()))
        vec=np.array([[v for j,v in sorted(t)[-L:]] for t in chains.values()])
        checks={k:mixing(vec[:,:,j]) for j,k in enumerate(('N0','hub_fraction','distance','gram','cdf'))}
        local=[z['local_dimension'] for z in d if z['local_dimension']!=None]
        result.append(dict(N4=n,count=len(rows),R=R,chains=len(chains),mixing=checks,shortest_chain=L,
           median_distance=float(np.median([z['median'] for z in d])),
           mean_hub_fraction=float(vec[:,:,1].mean()),mean_gram=float(np.mean([z['gram'] for z in d])),
           mean_per_history_cdf_error=float(np.mean([z['cdf'] for z in d])),
           mean_local_dim=float(np.mean(local)) if local else None,mean_cdf=means.mean(0).tolist(),
           origin_covariance=within.tolist(),between_covariance=None if cov is None else cov.tolist(),
           corrected_trace=None if rem is None else float(np.trace(rem)),
           corrected_mode_powers=None if rem is None else np.linalg.eigvalsh(rem)[::-1].tolist()))
    power=None
    if len(result)>=3:
        power=float(np.polyfit(np.log([z['N4'] for z in result]),np.log([z['R'] for z in result]),1)[0])
    return dict(radius_power=power,sizes=result)
if __name__=='__main__':
    with open(sys.argv[1]) as inp:
        z=analyze([json.loads(x) for x in inp if x.strip()])
    with open(sys.argv[2],'x') as out:json.dump(z,out,indent=2,allow_nan=False)
