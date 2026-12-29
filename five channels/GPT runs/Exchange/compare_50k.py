"""Compare matched data, with separate trajectories for the configuration and the sampling slot."""
from paired_50k import pilot,folders,monitor,read,check,d,first,stop,verify_checkpoint,here
import numpy as np,json,sys
def peak(p,k):
    folder=p/('block_%08d'%k)
    r=verify_checkpoint(folder,k)
    result={}
    for it in r['items']:
        s=it['state']
        with np.load(folder/it['file'],allow_pickle=False) as a:
            v=a['v'][:,0]
            order=np.bincount(a['p'][:,1:6].ravel(),minlength=len(v))
            check(max(s['O'])==int(order.max()),'peak order')
            result[s['id']]=dict(peak=int(order.max()),keys=set(map(int,v[order==order.max()])))
    return result
def stats(rows):
    q=np.array([x['q'] for x in rows])
    f=np.array([max(x['O'])/x['N4'] for x in rows])
    n=np.array([x['N41'] for x in rows])
    # Effective populated layers is a profile diagnostic. It does not fit a target shape.
    v=np.array([x['V'] for x in rows],float)
    eff=np.sum(v,axis=1)**2/np.sum(v*v,axis=1)
    def split(a):return [float(np.mean(t)) for t in np.array_split(a,2)]
    return dict(proxy_halves=split(q),peak_share_halves=split(f),effective_layers_halves=split(eff),
        mean_N41_halves=split(n),N41_range=[int(min(n)),int(max(n))],proxy_last_quarter=float(np.mean(q[-len(q)//4:])))
def analyze(path,k0,k1):
    s=peak(pilot,0)
    f=peak(path,k1)
    result=monitor.summary(monitor.stream(path,k0),2)
    starts=read(path/'design.json')
    target=[i for i,l in enumerate(starts['lams']) if l==0]
    by_id=[[] for _ in s];by_slot={i:[] for i in target}
    num=k0
    for row in monitor.stream(path,k0):
        num+=1;check(num==row['epoch'],'gap in output')
        for i,x in enumerate(row['slots']):
            by_id[x['id']].append(x)
            if i in target:by_slot[i].append(x)
    check(num==k1,'wrong length')
    return dict(epochs=k1-k0,elapsed_epoch_seconds=result['seconds'],adjacent_swap_acceptance=result['adjacent_swap_acceptance'],
         block_acceptance=result['block_acceptance'],target_slots={i:stats(z) for i,z in by_slot.items()},
         by_start=[dict(start=label,round_trips=result['slot_round_trips'][i],proxy_band_crossings=result['walker_band_crossings'][i],
          initial_peak=s[i]['peak'],final_peak=f[i]['peak'],original_peak_still_highest=bool(s[i]['keys'] & f[i]['keys']),
          **stats(z)) for i,(label,z) in enumerate(zip(['fresh8171','C40','fresh3299','C15'],by_id))])
if __name__=='__main__':
    if sys.argv[1:]==['--check']:
        t=analyze(pilot,0,250)
        check([x['round_trips'] for x in t['by_start']]==[10,12,8,3],'pilot')
        print('Checked against pilot',[(x['initial_peak'],x['final_peak']) for x in t['by_start']])
    else:
        report={name:analyze(path,first,stop) for name,path in zip(['exchange','ordinary'],folders)}
        report['notes']=['Only target slots are unbiased by design. Every walker can visit helpers.',
            'Both windows exclude 250 warmup epochs. Initial peak refers to the original input before warmup.',
            'Control slot 2 is one of four ordinary controls. Compare across all four.',
            'Band crossings use the exploratory instantaneous proxy. No phase or equilibrium decision.']
        d.write(here/'comparison_50k.json',report)
        print('Saved comparison_50k.json')
