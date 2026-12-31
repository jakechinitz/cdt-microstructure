import csv,sys,json
from pathlib import Path
import numpy as np
import analyze
webs=['H1','H2','H3','H4']
tags=['primary','repeat']
modes=['dual','strict','level','arrows','alllower']
scales=['1%','10%','step']
def y_at(b,n,target):
    if target=='step':return 1.,np.log(b[:,1])
    goal=np.log({'1%':.01,'10%':.10}[target]*n)
    v=np.log(b)
    med=np.median(v,0)
    j=int(np.searchsorted(med,goal))
    if j>=len(med):return np.nan,None
    assert j>0 and med[j]>med[j-1]
    f=(goal-med[j-1])/(med[j]-med[j-1])
    return j-1+f,(1-f)*v[:,j-1]+f*v[:,j]
def quart(d):
    k=len(d)*.25
    cutoff=np.sort(d)[int(np.ceil(k))-1]
    x=(d<cutoff).astype(float)
    x[d==cutoff]=(k-x.sum())/(d==cutoff).sum()
    assert np.isclose(x.sum(),k)
    return x/k
def geometry(z,ns):
    layer=z['layer'][:ns];near=z['near'][:ns];nb=z['nb'][:ns]
    O=z['O'];cnt=z['cnt'];K=len(O)
    active=5*cnt>=4*cnt.max()
    assert active[layer].all()
    idx=[np.where(layer==t)[0] for t in range(K)]
    adj=[(t,(t+1)%K) for t in range(K) if active[t] and active[(t+1)%K]]
    pairs=[(u,w) for u,w in adj if len(idx[u]) and len(idx[w]) and O[u]!=O[w]]
    def avg(x):
        return np.mean(x,axis=0) if len(x) else np.full(ns,np.nan)
    def add(ii):
        return np.bincount(ii,minlength=ns)/len(ii)
    base=[add(idx[u])-add(idx[w]) for u,w in pairs]
    h=avg([x*np.sign(O[u]-O[w]) for x,(u,w) in zip(base,pairs)])
    parity=np.sign(sum(((-1)**u)*np.log(O[u]/O[w]) for u,w in pairs))
    hp=avg([x*((-1)**u)*parity for x,(u,w) in zip(base,pairs)]) if parity else np.full(ns,np.nan)
    def vec(ii):
        a=np.zeros(ns);a[ii]=quart(near[ii])-quart(-near[ii])
        return a
    g=[vec(ii) for ii in idx if len(ii)>=8]
    gt=[vec(ii) for ii in [np.where((layer==t)&(nb==k))[0] for t in np.flatnonzero(active) for k in (1,2,3,4)] if len(ii)>=8]
    return dict(adjacent=len(adj),pairs=len(pairs),slabs=int(active.sum()),near_pairs=len(g),
       strata=len(gt),near_distance=float(avg(g)@near)),dict(high=h,parity=hp,near=avg(g),matched=avg(gt))
def evaluate(z,tag,ns):
    n=int(z['n']);meta,w=geometry(z,ns)
    info=dict(window=tag,web=str(z['name']),t=int(z['t']),samples=ns,**meta)
    results=[]
    for mode in modes:
        b=z[mode][:ns];assert b.min()==1 and b.max()<=n
        for sc in scales:
            rad,y=y_at(b,n,sc)
            row=dict(info,mode=mode,scale=sc,radius=rad,spread=y.std() if y is not None else np.nan)
            for k,x in w.items():row[k]=float(x@y) if y is not None else np.nan
            results.append(row)
    last=z['strict'][:ns,-1]
    row=dict(info,median=float(np.median(last)),maximum=int(max(last)),stuck=float(np.mean(last==1)),
        reached1=float(np.mean(last>=.01*n)),reached10=float(np.mean(last>=.10*n)),
        **{k:float(x@np.log(last)) for k,x in w.items()})
    return results,row
def collect():
    q=[];tail=[];missing=0
    for tag in tags:
        for r in analyze.get(tag):
            f=Path(f"obs_{r['name']}_{r['t']}.npz")
            if not f.exists():
                missing+=1
                continue
            with np.load(f) as t:z=dict(t)
            assert z['hash']==r['hash'] and z['name']==r['name'] and z['t']==r['t']
            assert np.array_equal(z['cnt'],r['slabs']) and np.array_equal(z['O'],r['O'])
            assert len(np.unique(z['origin']))==384 and z['n']==r['n']
            for ns in [384,96]:
                vals,last=evaluate(z,tag,ns)
                q.extend(vals);tail.append(last)
    return q,tail,missing
def summarize(q):
    out=[]
    for tag in tags:
        for ns in (384,96):
            for mode in modes:
                for scale in scales:
                    rows=[r for r in q if (r['window'],r['samples'],r['mode'],r['scale'])==(tag,ns,mode,scale)]
                    if len(rows)!=16:continue
                    base=np.mean([r['spread'] for r in rows if r['web'] in webs[:2]])
                    for web in webs:
                        x=[r for r in rows if r['web']==web]
                        a=dict(window=tag,samples=ns,mode=mode,scale=scale,web=web,
                         scored=sum(int(np.isfinite(r['spread'])) for r in x))
                        for k in ['radius','spread','high','parity','near','matched']:
                            z=np.array([r[k] for r in x])
                            if k in ['radius','spread']:a[k]=np.mean(z)
                            else:
                                a[k]=np.exp(np.mean(z));a[k+'_abs']=np.exp(np.mean(abs(z)))
                        a['spread_vs_calm']=a['spread']/base if base>0 else np.nan
                        out.append(a)
    return out
def calls(out):
    decisions=[]
    for ns in [384,96]:
        for mode in modes:
            for web in webs:
                s=[r for r in out if (r['samples'],r['mode'],r['web'])==(ns,mode,web) and r['scale']!='step']
                if len(s)!=4:continue
                v=dict(samples=ns,mode=mode,web=web)
                for tag in tags:
                    z=np.array([r['spread_vs_calm'] for r in s if r['window']==tag])
                    v[tag]=('reference' if web in webs[:2] else 'unavailable' if not np.isfinite(z).all() else 'same' if max(z)<=1.25 else 'uneven' if min(z)>1.25 else 'mixed')
                for k in ['high','parity','near','matched']:
                    z=np.array([r[k] for r in s])
                    v[k]='unavailable' if not np.isfinite(z).all() else 'higher' if min(z)>1.25 else 'lower' if max(z)<.80 else 'no warning'
                decisions.append(v)
    return decisions
if __name__=='__main__':
    q,tail,n=collect()
    out=summarize(q)
    d=calls(out)
    for r in out:
        if r['samples']==384 and r['scale']!='step':
            print(r['window'],r['mode'],r['web'],r['scale'],*[round(r[k],3) for k in ['radius','spread','spread_vs_calm','high','parity','near','matched']])
    print('missing',n)
    if '--save' in sys.argv:
        assert not n and len(q)==960 and len(out)==240 and len(d)==40
        for k,y in [('obs_frames',q),('obs_strict',tail),('obs_groups',out),('obs_decisions',d)]:
            analyze.output(k+'.csv',y)
