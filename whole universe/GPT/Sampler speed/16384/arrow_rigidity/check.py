"""Independent read-only check of spatial incidence and sign propagation."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from struct import unpack_from
from fractions import Fraction
import json,sys
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here))
from build import OFFSET
from whole_run import decode

def test(path,k):
    b=path.read_bytes()
    _,n,m,_=decode(b,k)
    E={};F=set();D=set();walls={};ts=set();tt=set()
    for i in range(m):
        r=unpack_from('<25i',b,OFFSET+100*i)
        v=r[:5]
        assert len(set(v))==5
        T={}
        for (x,y),l in zip(combinations(v,2),r[5:15]):
            if y<x:x,y,l=y,x,-l
            assert l in (-1,0,1) and E.setdefault((x,y),l)==l
            if l:
                assert T.setdefault(x,-l)==-l and T.setdefault(y,l)==l
        assert tuple(sorted(Counter(T.values()).values())) in ((1,2),(1,3),(1,4),(2,2),(2,3))
        for e in combinations(sorted(v),2):
            assert bool(E[e])==(T.get(e[0],0)*T.get(e[1],0)<0)
        for f in combinations(sorted(v),3):
            if all(not E[e] for e in combinations(f,2)):F.add(f)
        for d in combinations(sorted(v),4):
            spatial=all(not E[e] for e in combinations(d,2))
            if spatial:D.add(d)
            tip=next(x for x in v if x not in d)
            walls.setdefault(d,[]).append((i,T[tip] if spatial else 0))
    inc=Counter(f for d in D for f in combinations(d,3))
    assert set(inc)==F and set(inc.values())=={2}
    assert {e for e,l in E.items() if l==0}=={e for d in D for e in combinations(d,2)}
    adj=[[] for _ in range(m)]
    for d,owners in walls.items():
        (i,a),(j,b)=owners
        assert i!=j and a==-b and ((d in D)==bool(a))
        adj[i].append(j);adj[j].append(i)
    seen={0};q=[0]
    for i in q:
        for j in adj[i]:
            if j not in seen:seen.add(j);q.append(j)
    assert len(q)==m
    for (x,y),l in E.items():
        if l:ts.add(x if l==1 else y);tt.add(y if l==1 else x)
    assert ts==tt and len(ts)==n
    return dict(pieces=m,spatial_edges=sum(not l for l in E.values()),spatial_triangles=len(F),spatial_tetrahedra=len(D))

if __name__=='__main__':
    a=here/'tests'/'whole'/'arrows'
    data=json.loads((a/'comparison.json').read_text())
    for t in data:
        assert (a/('whole'+t+'.log')).read_bytes()==(a/('simple'+t+'.log')).read_bytes()
        print(t,test(a/(t+'.state'),10),data[t][-1],flush=True)
    for k in [20,30]:
        for s in ['even','stutter']:
            print(s,k,test(here/'stress_starts'/(s+str(k))/'wide.state',k),flush=True)
    for k in [20,30]:
        d=here/('whole'+str(k))
        assert 'r<4)tent_step();else if(r<8)extra(1);else if(r<14)extra(2);else if(r<16)attemptC();else step();' in (d/'Volume transfer'/'exchange.h').read_text()
        assert 'paired=1;' in (d/'Volume transfer'/'longrun_k.h').read_text()
        assert 'um<.98?5:6' in (d/'Contact bridge'/'scan_kernel.h').read_text()
    print('main sweep nominal null fraction',Fraction(4+6,48)+Fraction(32,48)*Fraction(2,100))
