"""Exploratory within-walker diagnostic. First 24k measured sweeps, with attention to second 12k.
All logs are frozen to the same epochs. Do not apply Rule 71 cutoffs to these statistics.
"""
import numpy as np, json
from paired_50k import first,folders,verify_checkpoint,monitor,here
from exchange_math import w
def run(p):
    rows=[]
    for r in monitor.stream(p,first):
        if r['epoch']>first+6000:break
        rows.append(r)
    assert [r['epoch'] for r in rows]==list(range(first+1,first+6001))
    # Counts of simplex-vertex incidences by layer from archived full triangulations.
    full=[[] for _ in range(4)]
    for e in range(300,6251,100):
        d=p/('block_%08d'%e)
        for slot,it in enumerate(verify_checkpoint(d,e)['items']):
            v=it['state'];i=v['id']
            assert rows[e-first-1]['slots'][slot]==v
            with np.load(d/it['file'],allow_pickle=False) as a:
                t=a['v'][:,1];degree=np.bincount(a['p'][:,1:6].ravel(),minlength=len(t))
                hit=np.bincount(t,weights=degree)
                peak=np.zeros(80);np.maximum.at(peak,t,degree)
                assert np.array_equal(peak,v['O']) and hit.sum()==5*v['N4']
                full[i].append((e-first,slot,np.log(hit)))
    windows=(np.arange(80)[:,None]+np.arange(8))%80
    out=[]
    def ratio(a):return float(np.exp(a[::2].mean()-a[1::2].mean()))
    for i in range(4):
        obs=[next(v for v in r['slots'] if v['id']==i) for r in rows]
        O,V,N=[np.log(np.array([v[k] for v in obs])) for k in ('O','V','nv')]
        trial={}
        for start,mid,stop in [(0,3000,6000),(3000,4500,6000)]:
            vol=np.exp(N[start:mid]).mean(0)
            eligible=np.flatnonzero(vol[windows].min(1)>.3*vol.max())
            contrast=O[start:mid].mean(0)[windows]@w
            def best(x):return int(eligible[np.argmax(np.abs(x[eligible]))])
            a=best(contrast);idx=windows[a]
            s=np.sign(contrast[a]);b=best(O[mid:stop].mean(0)[windows]@w)
            ys=[k for k in range(mid,stop) if rows[k]['slots'][2]['id']==i]
            test=np.arange(mid,stop)
            samp=[(e-1,z) for e,l,z in full[i] if mid<e<=stop]
            def values(ii):
                y=O[ii][:,idx].mean(0);z=V[ii][:,idx].mean(0)
                return dict(n=len(ii),O=np.exp(y).round().astype(int).tolist(),V=np.exp(z).round().astype(int).tolist(),
                    peak_ratio=ratio(y)**s,volume_ratio=ratio(z)**s,scaled_ratio=ratio(y-z)**s,contrast=float(y@w*s))
            shares=np.array([(O[k]-z)[idx] for k,z in samp])
            signed=shares@w*s
            trial[str(start)]=dict(idx=idx.tolist(),best_later=b,all=values(test),target_only=values(ys),
              peak_percent=(100*np.exp(shares.mean(0))).round(2).tolist(),peak_share_ratio=ratio(shares.mean(0))**s,
              frames_match=int((signed>0).sum()),n=len(signed),adjacent_directions=int((np.diff(shares.mean(0))*((-1.)**np.arange(7))*s<0).sum()))
        out.append(trial)
    return out
if __name__=='__main__':
    t=run(folders[0])
    with (here/'concentration_24k.json').open('x') as f:json.dump(t,f,indent=2)
    for i,z in enumerate(t):
        for k,m in z.items():
            print(i,k,m['idx'][0],m['best_later'],m['peak_percent'],round(m['peak_share_ratio'],3),m['frames_match'],m['n'],m['adjacent_directions'])
        print(z['3000']['target_only'])
