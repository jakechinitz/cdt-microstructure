"""Read-only diagnostics. The zero-bias slot estimates the target. A walker follows a web."""
import json,sys,math
from collections import Counter
from pathlib import Path
def summary(rows,target=2):
    swaps=Counter();tries=Counter();take=Counter()
    visits=Counter(); seen=[set() for _ in range(4)]
    far=[None]*4;turns=[0]*4
    band=[None]*4;changes=[0]*4
    lo=[math.inf]*4;hi=[-math.inf]*4
    num=0;secs=0.;Q=0.;low=math.inf;high=-math.inf
    def crossing(old,position,counts,i):
        if position is None:return
        if old[i]!=None and old[i]!=position:counts[i]+=1
        old[i]=position
    for r in rows:
        num+=1;secs+=r['seconds']
        assert sorted(x['id'] for x in r['slots'])==[0,1,2,3]
        for i,m in enumerate(r['moves']):take[i]+=m['taken']
        for i,j,ia,ib,lr,yes in r['swaps']:
            tries[i]+=1;swaps[i]+=yes
            assert r['slots'][i]['id']==(ib if yes else ia)
        for i,x in enumerate(r['slots']):
            j=x['id'];q=x['q']
            lo[j]=min(lo[j],q);hi[j]=max(hi[j],q)
            seen[j].add(i)
            crossing(far,i if i in [0,3] else None,turns,j)
            # Wide excursions on the instantaneous proxy, NOT the official L thresholds.
            crossing(band,0 if q<=.10 else 1 if q>=.16 else None,changes,j)
            if i==target:
                visits[j]+=1;Q+=q
                low=min(low,x['N41']);high=max(high,x['N41'])
    if not num:raise ValueError('empty selection')
    return dict(epochs=num,seconds=secs,adjacent_swap_acceptance=[swaps[i]/tries[i] if tries[i] else None for i in range(3)],
        block_acceptance=[take[i]/num for i in range(4)],target_slot=target,target_N41_minmax=[low,high],
        target_mean_proxy=Q/num,target_visits_by_walker=[visits[i] for i in range(4)],
        slot_round_trips=[k//2 for k in turns],walker_proxy_minmax=list(zip(lo,hi)),walker_band_crossings=changes,
        walker_slots=[sorted(v) for v in seen])
def stream(p,after):
    with (p/'exchange.jsonl').open() as f:
        for line in f:
            if not line.endswith('\n'):break
            row=json.loads(line)
            if row['epoch']>after:yield row
if __name__=='__main__':
    p=Path(sys.argv[1])
    d=json.loads((p/'design.json').read_text())
    assert d['lams'][d['target']]==0
    after=int(sys.argv[2]) if len(sys.argv)>2 else 0
    print(json.dumps(summary(stream(p,after),d['target']),indent=2))
