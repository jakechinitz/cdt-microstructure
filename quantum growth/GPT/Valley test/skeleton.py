from compare import *
def candidates(w,Q):
    neighbours=collections.defaultdict(set)
    for p in Q:
        for a,b in itertools.combinations(p,2):
            neighbours[a].add(b)
            neighbours[b]
    def cliques(prefix,ext):
        for v in ext:
            if len(prefix)==4:yield prefix+(v,)
            else:yield from cliques(prefix+(v,),ext&neighbours[v])
    M=sorted(cliques((),set(neighbours)))
    a,b=w.isok(M)
    ok=(abs(det(w.X,M))>1.e-8)&a&b
    possible=set(x for x,y in zip(M,ok) if y)
    assert set(Q)<=possible
    return sorted(possible)
def wallfilter(w,Q,C):
    fi,si=faces(w.X,Q)
    bd=collections.Counter()
    for f,s in zip(fi.tolist(),si.tolist()):bd[tuple(f)]+=s
    bd={f:s for f,s in bd.items() if s}
    F,G=faces(w.X,C)
    wall=collections.defaultdict(set)
    ends=collections.defaultdict(list)
    for i,(f,s) in enumerate(zip(F.tolist(),G.tolist())):
        wall[tuple(f),s].add(i%len(C))
        ends[i%len(C)].append((tuple(f),s))
    free=set(range(len(C)));fix=set();dead=set()
    # Represent each internal wall by two at-most-one clauses with equal occupancy.
    # External walls are occupied on the specified side only.
    clauses=[]
    for f in {f for f,s in wall}|set(bd):
        if f in bd:
            dead|=wall[f,-bd[f]]
            clauses.append((wall[f,bd[f]],None))
        else:clauses.append((wall[f,1],wall[f,-1]))
    edges=collections.defaultdict(set)
    for i,p in enumerate(C):
        for e in itertools.combinations(p,2):edges[e].add(i)
    needed=list(edges.values())
    def stabilize(fix,dead):
        while True:
            old=len(fix)+len(dead)
            for a,b in clauses:
                for side,other in ([(a,b),(b,a)] if b!=None else [(a,b)]):
                    assigned=side&fix
                    if assigned:
                        if len(assigned)>1:raise ValueError
                        dead.update(side-assigned)
                    avail=side-dead
                    if other==None or other&fix:
                        if not avail:raise ValueError
                        if len(avail)==1:fix.update(avail)
                    elif not avail:dead.update(other)
            for group in needed:
                if group&fix:continue
                avail=group-dead
                if not avail:raise ValueError
                if len(avail)==1:fix.update(avail)
            if fix&dead:raise ValueError
            if old==len(fix)+len(dead):return
    stabilize(fix,dead)
    assert set(Q).issuperset(C[i] for i in fix) and not set(Q).intersection(C[i] for i in dead)
    undecided=free-fix-dead
    print('common',len(fix),'ruled out',len(dead),'open',len(undecided),flush=True)
    return clauses,needed,fix,dead,undecided
if __name__=='__main__':
    for code in sys.argv[1:]:
        w,Q,r=data(code+'_1.15_1.95_0_3.4')
        C=candidates(w,Q)
        print(code,len(Q),len(C),flush=True)
        wallfilter(w,Q,C)
