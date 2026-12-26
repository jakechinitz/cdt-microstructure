"""Compare arithmetic action, phase of the amplitude sum and Euclidean log mean.
Uses only the stored rounded interaction data. No new geometric runs."""
from pathlib import Path
import json,cmath,math,collections,itertools
root=Path(__file__).resolve().parent
source=root.parents[1]/'Free webs 2026-12-26'/'Stretch test'
def get(n,k):
    by_gap=collections.defaultdict(list)
    for part in (0,1):
        for line in (source/f'w{n}_{part}.txt').read_text().splitlines():
            if line.startswith('#') or not line.strip():continue
            size,g,m,x,bad=map(float,line.split())
            assert n==size and not bad and m==int(m)
            by_gap[int(g)].append((int(m),x))
    rows=[];incomplete=[]
    for g,items in sorted(by_gap.items()):
        cnt=sum(m for m,x in items)
        if cnt!=n**3:
            incomplete.append([g,cnt]);continue
        # Rebuild orbit size multiset from all residue choices.
        c=collections.Counter(tuple(sorted((*q,(g-sum(q))%n))) for q in itertools.product(range(n),repeat=3))
        assert sorted(c.values())==sorted(m for m,x in items)
        avg=lambda f:sum(m*f(x) for m,x in items)/cnt
        a=avg(lambda x:cmath.exp(-1j*k*x))
        mean=avg(lambda x:x)
        span=k*(max(x for m,x in items)-min(x for m,x in items))
        rows.append(dict(gap=g,sites=cnt,mean=mean,phase=-cmath.phase(a)/k,modulus=abs(a),
                         real_log=math.log(avg(lambda x:math.exp(k*x)))/k,
                         phase_span=span,variance=avg(lambda x:(x-mean)**2)))
    assert [r['gap'] for r in rows]==list(range(len(rows)))
    known=6*1.4548**3*(n+1)
    sums={key:sum((2 if r['gap'] else 1)*r[key]/3 for r in rows) for key in ['mean','phase','real_log']}
    return dict(n=n,k=k,target=known,totals=sums,ratios={t:v/known for t,v in sums.items()},
                partial_excluded=incomplete,rows=rows)
if __name__=='__main__':
    data=[get(n,k) for k in (.0459,.0768) for n in (3,4)]
    for d in data:
        print(d['n'],d['k'],d['totals'],d['ratios'],min(r['modulus'] for r in d['rows']),max(r['phase_span'] for r in d['rows']))
    with (root/'values.json').open('x') as file:json.dump(data,file,indent=2)
