"""Current-only, uncoloured one-edge proposals, including the 17 exceptional swaps.
A trial lives on one connected web. Cells are tagged by side and index.
A state is a frozenset of (A index, A port, B index, even G).
An isolated site returns to a nameless pool. A new leaf has one frame orbit.
"""
import json,sys
from pathlib import Path
from collections import Counter
here=Path(__file__).resolve().parent
if (here.parent/'pocket/geometry.py').exists():sys.path.insert(0,str(here.parent/'pocket'))
from geometry import bond,quotient,analyse,rot
def inventory(W):
    return {(i,0) for i,r,j,g in W}|{(j,1) for i,r,j,g in W}
def valid(W):
    if not W:return False
    adj={k:set() for k in inventory(W)};busy=set();src=set()
    for a,p,b,g in W:
        if g not in rot or (a,b) in src or (a,0,p) in busy or (b,1,g[p]) in busy:return False
        src.add((a,b));busy.update([(a,0,p),(b,1,g[p])])
        adj[a,0].add((b,1));adj[b,1].add((a,0))
    ids={v:i for i,v in enumerate(sorted(adj))}
    q=[next(iter(ids))];seen=set(q)
    for a in q:
        for j in adj[a]-seen:seen.add(j);q.append(j)
    if len(q)!=len(ids):return False
    edges=[bond(ids[a,0],p,ids[b,1],g) for a,p,b,g in sorted(W)]
    V=quotient(edges)[0]
    if any(len({V((i,k)) for k in range(10)})<10 for i in ids.values()):return False
    if len(busy)==4*len(ids):
        try:analyse(edges,sphere=True)
        except AssertionError:return False # includes unresolved certificates
    return True
def proposals(W):
    for e in sorted(W):
        if valid(W-{e}):yield 'open',W-{e}
    V=inventory(W)
    busy={(a,0,p) for a,p,b,g in W}|{(b,1,g[p]) for a,p,b,g in W}
    free=[(a,t,p) for a,t in V for p in range(4) if (a,t,p) not in busy]
    for a,t,p in free:
        k=max(j for j,b in V if b!=t)+1
        e=(a,p,k,rot[0]) if not t else (k,p,a,rot[0])
        if valid(W|{e}):yield 'recruit',W|{e}
        if t:continue
        for b,u,z in free:
            if not u:continue
            for g in rot:
                if g[p]==z and valid(W|{(a,p,b,g)}):yield 'pair',W|{(a,p,b,g)}
def load(rows):return frozenset((a,p,b,tuple(g)) for a,p,b,*g in rows)
if __name__=='__main__':
    W=load(json.loads((here/'live_start.json').read_text())['initial'])
    assert valid(W)
    layer=list(proposals(W))
    assert len(layer)==40
    totals=Counter()
    for _,T in layer:
        a=list(proposals(T));totals.update(k for k,_ in a)
        assert ('pair',W) in a
    print('40 initial openings. Ordered second steps',totals)
    data=json.loads((here/'live_counterexample.json').read_text())
    S,T=map(lambda k:load(data[k]),['before','after'])
    assert valid(S) and valid(T)
    print('class',data['source'],'common bonds',len(S&T))
    for A,B in [(S,T),(T,S)]:
        Z=[A]
        for h in range(4):
            Z=[Y for W0 in Z for k,Y in proposals(W0) if len(Y^B)==len(W0^B)-1]
        print('shortest accepted orders',len(Z));assert Z and all(X==B for X in Z)
