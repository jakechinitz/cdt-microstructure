"""Build reversible single and paired-event candidates from saved 20-cell scalars.
A clock is tied to a cell and port. Both ends are kept while transporting frames.
The graph is read-only. No producer scripts are executed.
"""
from route_symmetry import adj,aut,switched,inv,mul,rot,ix,ids,M,swaps,en,autos
from beginning_audit import web,point,analyse
from size_kernel import edge_data
from collections import Counter,defaultdict
from functools import lru_cache
from dataclasses import dataclass
import numpy as np
from itertools import combinations
assert __debug__
ports=[(a,r) for a in range(20) for r in range(4)]
def perm(p):
    return np.array([4*p[a][0]+p[a][1][r] for a,r in ports])
def compose(p,t):
    return {a:(t[b][0],mul(t[b][1],g)) for a,(b,g) in p.items()}
def invert(p):return {b:(a,inv(g)) for a,(b,g) in p.items()}
def transport(D,p):
    return {(p[a][0],p[a][1][r]):(p[b][0],mul(p[b][1],mul(g,inv(p[a][1])))) for (a,r),(b,g) in D.items()}
def pair(D,k):
    b,g=D[k];return b,g[k[1]]
def cuts(D,Y):
    return tuple(k for k in ports if k[0]<10 and D[k]!=Y[k])
def asweb(D):
    return {(a,r):(b-10,rot.index(g)) for (a,r),(b,g) in D.items() if a<10}
def support(D,c):
    return {x for k in c for x in (k[0],D[k][0])}
def data(D):
    s=asweb(D);W=web(s)
    V,q,ff,_=point(W)
    f=dict(zip(s,ff))
    for k in tuple(f):f[pair(D,k)]=f[k]
    A=np.array([[int(v in f[k]) for v in q] for k in ports],dtype=np.int64)
    return A@A.T,A@np.array(list(q.values())),len(q)+20
def stats(D,c):
    # Cut support as the union of closed hexagonal faces in the current slice.
    s=asweb(D);W=web(s)
    V,q,ff,_=point(W);f=dict(zip(s,ff))
    _,r=edge_data(W);r=dict(zip(s,r))
    v=set.union(*(set(f[k]) for k in c));e=Counter(z for k in c for z in r[k])
    return len(v)-len(e)+len(c),max(e.values())
@dataclass
class Move:
    dest:int
    after:dict
    p:dict
    c:tuple
    n:int=1
    routes:tuple=()
    def transform(self):return perm(self.p)
def start():
    S={ix[c]:adj(s) for c,s in M.items()}
    singles=defaultdict(list)
    for c,s in M.items():
        i=ix[c]
        for m,j in swaps[c]:
            E=switched(s,m);p=next(aut(E,S[ix[j]]))
            assert transport(E,p)==S[ix[j]]
            singles[i].append(Move(ix[j],E,p,cuts(S[i],E)))
        assert len({tuple(u.after[k] for k in ports) for u in singles[i]})==len(singles[i])
    return S,singles
def makepair(S,singles):
    pairs=defaultdict(list)
    for i,D in S.items():
        tmp={}
        avail={frozenset((k,u.after[k]) for k in u.c) for u in singles[i]}
        for u in singles[i]:
            A=set(u.c);P=u.p;Q=invert(P);cells=support(D,u.c)
            for t in singles[u.dest]:
                E=transport(t.after,Q);c2=cuts(u.after,E)
                if A.intersection(c2) or not cells.intersection(support(u.after,c2)):continue
                assert len(c2)==2
                c=cuts(D,E);assert len(c)==4
                key=tuple((k,E[k]) for k in c)
                p=compose(P,t.p)
                assert transport(E,p)==S[t.dest]
                if key in tmp:
                    v=tmp[key];assert v.dest==t.dest
                    v.n+=1;v.routes+=((u.dest,u.c,c2),)
                else:
                    tmp[key]=Move(t.dest,E,p,c,1,((u.dest,u.c,c2),))
        pairs[i]=list(tmp.values())
        for v in pairs[i]:
            assert v.n in (1,2)
            v.both=all(frozenset((k,v.after[k]) for k in c) in avail for c in v.routes[0][1:])
            v.common=len(support(D,v.routes[0][1]) & support(D,v.routes[0][2]))
    for library in (singles,pairs):
        for i,V in library.items():
            for m in V:
                back=transport(S[i],m.p)
                matches=[b for b in library[m.dest] if b.after==back]
                assert len(matches)==1 and matches[0].n==m.n
                if library is pairs:
                    assert matches[0].common==m.common
            for j in S:
                assert sum(m.dest==j for m in V)*autos[ids[j]]==sum(m.dest==i for m in library[j])*autos[ids[i]]
    return pairs
def build():
    S,L=start();D=makepair(S,L)
    for i in S:
        print(i,'singles',len(L[i]),'pairs',len(D[i]),'histories',sum(m.n for m in D[i]),'types (common cells,orders)',dict(Counter((m.common,m.n) for m in D[i])))
    print('all',sum(map(len,L.values())),sum(map(len,D.values())),sum(m.n for row in D.values() for m in row))
    print('from 1',Counter((u.dest,u.n,u.both) for u in D[1]))
    print('pair transitions from 1, (Euler,max multiplicity), before and after',Counter((m.n,stats(S[1],m.c),stats(m.after,m.c)) for m in D[1]))
    return S,L,D
if __name__=='__main__':build()
