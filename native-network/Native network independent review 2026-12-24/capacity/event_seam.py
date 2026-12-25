"""Can the actual original join identify the six-event family with no external labels?"""
from event_partition import *
def run():
    S,L=start();D=S[1];d=3504
    V,q,faces,_=point(web(asweb(D)))
    seam=[frozenset([k,pair(D,k)]) for k,a in zip(asweb(D),faces) if set(a)=={p for p in q if q[p]<1}]
    assert len(seam)==2
    print('seam',seam)
    T={x:{k:next((L[1][j].after[k] for j in bits(x) if L[1][j].after[k]!=D[k]),D[k]) for k in ports} for x in range(full+1) if not x&~d}
    cl={0:1};seen=defaultdict(set);multip=Counter()
    mids=Counter()
    for x,W in T.items():
        if x:
            y=x^(x&-x);p=next(aut(T[y],S[cl[y]]))
            a=transport(W,p);cl[x],=[m.dest for m in L[cl[y]] if m.after==a]
        assert all(pair(W,k)==pair(D,k) for a in seam for k in a)
        ends={a for e in seam for a,r in e}
        mid={W[a,r][0] for a in ends for r in range(4)}-ends
        assert len(mid)==12
        p=next(aut(W,S[cl[x]]))
        mid2={p[a][0] for a in mid}
        option=[m for m in L[cl[x]] if support(S[cl[x]],m.c)<=mid2]
        assert all(any(transport(T[x^(1<<j)],p)==m.after for m in option) for j in bits(d))
        mids[cl[x],len(option)]+=1
        for p in aut(W,S[cl[x]]):
            def edge(e):return frozenset((p[a][0],p[a][1][b]) for a,b in e)
            ss=frozenset(map(edge,seam))
            J={tuple(sorted(transport(T[x^(1<<i)],p).items())): (x>>i)&1 for i in bits(d)}
            for kind,marks in [('none',[0]),('either',ss),('both',[ss])]:
                for mark in marks:
                    key=kind,cl[x],mark
                    seen[key].add((frozenset(J),frozenset(J.items())))
                    multip[key]+=1
    print('midpoint rule by class and number of eligible swaps',mids)
    for kind in ['none','either','both']:
        groups=[v for (j,_,_),v in seen.items() if j==kind]
        print(kind,'ambiguity by next move set and by directions',Counter((len({a for a,b in v}),len(v)) for v in groups))
        print('max per class',[(k,max(len(v) for (j,a,z),v in seen.items() if a==k and j==kind)) for k in sorted(set(cl.values()))])
    # Distinguish absence of a seam mark from keeping a seam in the current web
    for x in [0,d]:
        V,q,f,_=point(web(asweb(T[x])))
        print(x,'current six-point join',[(k,pair(T[x],k)) for k,a in zip(asweb(T[x]),f) if set(a)=={p for p in q if q[p]<1}])
if __name__=='__main__':run()
