import numpy as np,csv,sys
from pathlib import Path
from statistics import harmonic_mean
fields=['share','N0','distance','noninteger']
def load(stem):
    t=np.loadtxt(stem+'.times',delimiter=',',ndmin=2)
    x=np.genfromtxt(stem+'.csv',delimiter=',',names=True)
    assert np.array_equal(t[:,0],x['sweep'][1:])
    return x,t
def ess(x):
    u=x-x.mean()
    if not u.any():return 0.
    c=np.correlate(u,u,'full')[len(x)-1:]
    pairs=c[:len(x)//2*2].reshape(-1,2).sum(1)/c[0]
    tau=max(1.,2*np.clip(np.minimum.accumulate(pairs),0,None).sum()-1)
    return len(x)/tau
def save(name,rows):
    with open(name,'x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def pilot():
    out=[];rates=[]
    for b in (1,3,6,12):
        rows=[]
        for s in ('thin','spread'):
            x,t=load(f'pilot{b}_{s}')
            i=len(t)//4;u=x[i+1:];dt=t[-1,1]-t[i-1,1]
            rows.append(dict(slots=b,start=s,sweeps=int(u[-1]['sweep']),time=dt,**{k:ess(u[k]) for k in fields}))
        out.extend(rows)
        rr={k:sum(r[k] for r in rows)/sum(r['time'] for r in rows) for k in fields}
        score=harmonic_mean(rr.values())
        rates.append(dict(slots=b,score=score,**rr))
        print(b,*(round(z,4) for z in [score,*rr.values()]))
    save('pilot_stats.csv',out);save('rates.csv',rates)
    best=max(rates[1:],key=lambda r:r['score'])['slots']
    with open('slots.txt','x') as f:print(best,file=f)
    print('chosen',best)
if __name__=='__main__':pilot()
