"""Check all new internal four-consecutive-tick walls. A and B are complementary masks."""
import json
from collections import Counter,defaultdict
from pathlib import Path
from itertools import combinations
here=Path(__file__).resolve().parent
def audit(r):
    times=r['times']
    c=Counter()
    for m in r['shellB']:
        vals=[times[i][(m>>i)&1] for i in range(5)]
        for j in range(5):
            u=m^(1<<j)
            if u<=m or u not in r['shellB']:continue
            t=sorted(vals[:j]+vals[j+1:])
            if t[3]-t[0]!=3:continue
            a,b=sorted(times[j])
            c['past_only' if b<t[0] else 'future_only' if a>t[3] else 'ok']+=1
    return c
if __name__=='__main__':
    data=json.loads((here.parent/'check_20261225_222117_105118'/'catalogue.json').read_text())
    r=json.loads((here.parent/'mixer_20261225_222432_676054.json').read_text())['rule']
    print('selected',audit(r))
    for s in ('shellA','shellB'):
        print(s,Counter(min(r['times'][i][(m>>i)&1] for i in range(5)) for m in r[s]))
    print('all',len(data),Counter(x['past_only']+x['future_only'] for x in map(audit,data)))
