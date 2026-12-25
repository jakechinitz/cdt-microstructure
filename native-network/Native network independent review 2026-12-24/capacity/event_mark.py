"""Can a relational mark recover the event boundary from an intermediate slice?"""
from event_partition import *
def run():
    S,L=start();D=S[1];ms=L[1]
    def E(x):
        return {k:next((ms[j].after[k] for j in bits(x) if ms[j].after[k]!=D[k]),D[k]) for k in ports}
    d=3504
    U=E(d)
    print('active',sorted(set.union(*(support(D,ms[j].c) for j in bits(d)))))
    assert all(U[0,i]==D[0,i] for i in range(4))
    print('images of cell 0',Counter(p[0][0] for p in aut(D,U)))
    print('face q cell 0',data(D)[1][:4],data(U)[1][:4])
    xs=[x for x in range(4096) if not x&~d];webs={x:E(x) for x in xs}
    keys=defaultdict(set);cl={0:1}
    def freeze(A):return tuple(A[k] for k in ports)
    for x in xs:
        if x:
            y=x^(x&-x);p=next(aut(webs[y],S[cl[y]]))
            a=transport(webs[x],p);cl[x],=[m.dest for m in L[cl[y]] if m.after==a]
        for p in aut(webs[x],S[cl[x]]):
            nxt=frozenset(freeze(transport(webs[x^(1<<i)],p)) for i in bits(d))
            for c in [None,*range(20)]:
                for frame in (range(6) if c!=None else [0]):
                    z=None if c==None else (p[c][0],p[c][1][frame-2]) if frame>=2 else p[c] if frame else p[c][0]
                    keys[c,frame,cl[x],z].add(nxt)
    for c in [None,*range(20)]:
        print('mark',c,'ambiguity (cell only, with oriented ports, one port 0,1,2,3)',[max(len(v) for (j,f,_,_),v in keys.items() if j==c and f==frame) for frame in (range(6) if c!=None else [0])])
    for frame in [0,1,*range(2,6)]:
        group=defaultdict(set)
        for (c,f,a,z),v in keys.items():
            if c!=None and f==frame:group[a,z].update(v)
        print('unknown initial cell with frame option',frame,max(map(len,group.values())))
    for c in [None,0]:
        print('class breakdown',c,[(k,max(len(v) for (j,f,a,_),v in keys.items() if j==c and not f and a==k)) for k in sorted(set(cl.values()))])
if __name__=='__main__':run()
