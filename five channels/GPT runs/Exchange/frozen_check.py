"""Negative control. Exchange four saved summaries while holding every geometry fixed."""
from driver import *
from monitor import summary
def frozen():
    gen=np.random.default_rng(74955)
    # Each record is a real immutable archived frame, no replica dynamics.
    X=[]
    for i,n in enumerate(['C40','C40B','C15','C15B']):
        with (home.parent/(n+'_metrics.jsonl')).open() as f:
            m=next(m for m in map(json.loads,f) if m['since']==150000)
        X.append(dict(id=i,q=score(m),N41=sum(m['V']) if 'V' in m else m['N41']))
    for k in range(2000):
        s=exchange(X,LAM,k,gen)
        yield dict(epoch=k+1,seconds=0,swaps=s,slots=X,moves=[])
if __name__=='__main__':
    r=summary(frozen())
    assert min(r['slot_round_trips'])>0 and not any(r['walker_band_crossings'])
    r.pop('block_acceptance')
    print(json.dumps(r,indent=1))
