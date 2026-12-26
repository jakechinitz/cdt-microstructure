"""Independently locate witnesses using untrimmed primitive simplices and verify
all unit-only paths using a second forward search with exact family counts."""
from proof import *
import sys
from collections import Counter,defaultdict
import datetime
sys.path.insert(0,str(here.parents[4]))
from direct import History
def verify_source(n,rows):
    L=16+3*n;w=History(n,L+5,[(0,0,0,8)])
    times=w.ticks()
    targets={tuple(rows[k]['points']) for k in indices}
    es={e for f in targets for e in itertools.combinations(f,2)}
    R=defaultdict(Counter)
    for f,_ in w.P:
        if f in targets:targets.remove(f)
        for a0,b0 in itertools.combinations(range(5),2):
            e=f[a0],f[b0]
            if e in es:R[e][b0-a0]+=1
    assert not targets
    U=defaultdict(list)
    for (i,k),j in w.arrows.items():
        if times[j]==times[i]+1:U[i].append((k,j))
    def lengths(a0,b0):
        seen={(a0,(0,0,0,0))}
        for _ in range(times[b0]-times[a0]):
            seen={(v,h[:k]+(h[k]+1,)+h[k+1:]) for u,h in seen for k,v in U[u]}
        return {4*sum(r*r for r in h)-sum(h)**2 for v,h in seen if v==b0}
    extra=defaultdict(set)
    for k in indices:
        q=rows[k]
        for j0,e in enumerate(itertools.combinations(q['points'],2)):
            assert times[e[1]]-times[e[0]]==q['ticks'][j0]
            hist=tuple(R[e][v] for v in range(1,5))
            assert sum(hist)==q['incidence'][j0]
            assert sum((i+1)*m for i,m in enumerate(hist))==q['rank_sum'][j0]
            unit=q['unit'][j0]
            assert lengths(*e)==({unit} if unit>=0 else set())
            if unit<0:extra[str(variables[-q['q'][j0]-2])].add(hist)
    result={k:sorted(v) for k,v in extra.items()}
    print('verified',n,'distinct edges',len(es),result,flush=True)
    return result
if __name__=='__main__':
    rows=json.loads(sorted(here.glob('forms_5_*.json'))[-1].read_text())
    V=verify_source(5,rows)
    with (here/datetime.datetime.now().strftime('independent_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(V,f)
