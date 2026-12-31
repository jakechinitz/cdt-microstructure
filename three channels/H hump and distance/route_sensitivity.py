"""Descriptive check added after looking at part of the first set. No change to registered decision."""
from paired_analysis import *
def check(r):
    n=np.array(r['mass'])
    valid=20*n>=7*n.max()
    inside=valid&np.roll(valid,1)&np.roll(valid,-1)
    rad=np.full((len(n),4),np.nan)
    for idx,(a,b) in r['h'].items():
        j=int(idx)
        rad[j]=np.r_[radii(a,2,n[j]),radii(b,2,n[j])]
    y=np.log(rad/np.cbrt(n[:,None]))
    z=100*(y-.5*(np.roll(y,1,0)+np.roll(y,-1,0)))
    unsigned=np.mean(np.abs(z[inside]),0)
    assert unsigned[1]+1e-10>=abs(metrics(r)['inside']) and unsigned[3]+1e-10>=abs(metrics(r)['through'])
    return unsigned,rad,z,inside
if __name__=='__main__':
    changes=[]
    for tag in ['primary','repeat']:
        for r in orig.get(tag):
            p=Path("paired_%s_%s.json"%(r['name'],r['t']))
            q=json.load(p.open())
            unsigned,rad,z,ok=check(q)
            for j in np.flatnonzero(ok):
                changes.append(dict(window=tag,web=r['name'],t=r['t'],layer=j,volume=q['mass'][j],
                  in10=rad[j,0],in90=rad[j,1],out10=rad[j,2],out90=rad[j,3],
                  local_in10=z[j,0],local_in90=z[j,1],local_out10=z[j,2],local_out90=z[j,3]))
    orig.output("individual_layers.csv",changes)
    for tag in ('primary','repeat'):
        for web in orig.par:
            v=[r for r in changes if (r['window'],r['web'])==(tag,web)]
            def ma(k):
                return np.mean([np.mean([abs(r[k]) for r in v if r['t']==t]) for t in sorted(set(r['t'] for r in v))])
            print(tag,web,'layerwise |change|',round(ma('local_in90'),2),round(ma('local_out90'),2))
