"""All simultaneous choices of the original 12 disjoint port pairs.
Endpoint-only tests separated from the existing local arc rule.
"""
from event_graph import *
from geometry import quotient
from itertools import product
from math import factorial
import networkx as nx
def inspect(S,ms):
    W=web(S);N=len(W)//2
    neighbors=Counter(a for a,r in S)
    if any(len({S[a,r][0] for r in range(4)})!=4 for a in neighbors):return 'duplicate',0,0
    V,E,G,ports=quotient(W)
    if any(len({V((k,j)) for j in range(10)})<10 for k in range(N)):return 'pinch',0,0
    n=len({V((k,j)) for k in range(N) for j in range(10)})
    ring=len({E(e) for e in G})
    if n+N!=ring:return 'link',ring,0
    try:
        a=analyse(W,sphere=True)
        assert a[-1]==a[-2]==0
    except AssertionError:return 'unresolved',ring,0
    pts=dict(zip(S,point(W)[2]));ed=dict(zip(S,edge_data(W)[1]))
    good=0
    for i,u in enumerate(ms):
        a,b=u.c
        v=len(pts[a]&pts[b]);e=len(ed[a]&ed[b])
        if 0<e<6 and v==e+1:good|=1<<i
    return 'OK',ring,good
def scan():
    D,L=start();S=asweb(D[1]);ms=L[1]
    assert len(set(k for m in ms for k in m.c))==24
    out={};res=Counter()
    updates=[{k:asweb(m.after)[k] for k in m.c} for m in ms]
    for mask in range(1<<len(ms)):
        Y=dict(S)
        for j,a in enumerate(updates):
            if mask>>j&1:Y.update(a)
        a,r,g=inspect(Y,ms);res[mask.bit_count(),a]+=1
        if a=='OK':out[mask]=(r,g)
    print('states by order',sorted(res.items()))
    print('total by endpoint',Counter({a:sum(v for (_,b),v in res.items() if a==b) for a in set(x[1] for x in res)}))
    return ms,out
def check(ms,out):
    print('all candidate toggle pairs', [m.c for m in ms])
    for arc in [True,False]:
        def go(x,i):
            y=x^(1<<i)
            if y not in out or (arc and not ((out[x][1]&out[y][1])>>i&1)):return x
            return y
        reached=[0];seen={0}
        for x in reached:
            for i in range(12):
                y=go(x,i)
                if y not in seen:seen.add(y);reached.append(y)
        diamond=Counter();bl=Counter()
        for x in seen:
            for i,j in combinations(range(12),2):
                y=go(go(x,i),j);z=go(go(x,j),i)
                if y!=z:
                    diamond[i,j]+=1
                    if out[y][0]!=out[z][0]:bl[i,j]+=1
        G=nx.Graph();G.add_nodes_from(range(12));G.add_edges_from(bl)
        real={0:1}
        for x in sorted(seen-{0}):
            real[x]=sum(real.get(x^(1<<i),0) for i in range(12) if (x>>i&1) and go(x,i)!=x)
        print('arc',arc,'reachable incl reverse',len(seen),'monotone',sum(z>0 for z in real.values()),'all twelve',real.get(4095,0),'of',factorial(12))
        print('from start conflicting pairs',sum(go(go(0,i),j)!=go(go(0,j),i) for i,j in combinations(range(12),2)))
        print('all states conflicting clocks by state, by rings',len(diamond),len(bl),'ring conflicts components',sorted(map(len,nx.connected_components(G))))
        print('per order [j,reachable,full order,seqs]',[(j,sum(x.bit_count()==j for x in seen),sum(x.bit_count()==j and y==factorial(j) for x,y in real.items()),sum(y for x,y in real.items() if x.bit_count()==j)) for j in range(13)])
        print('ring histogram',sorted(Counter(out[z][0] for z in seen).items()))
        if not arc:
            for j in range(2,13):
                L=[(x,i,k) for x in sorted(seen) if x.bit_count()==j-2 for i,k in combinations(range(12),2) if not (x>>i&1 or x>>k&1) and out[go(go(x,i),k)][0]!=out[go(go(x,k),i)][0]]
                if L:
                    x,i,k=L[0];print('first endpoint-only conflict',x,i,k,[(z,out.get(z)) for z in (x,x^(1<<i),x^(1<<k),x^(1<<i)^(1<<k))]);break
    print('full simultaneous choice',out.get(4095))
if __name__=='__main__':check(*scan())
