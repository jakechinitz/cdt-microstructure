"""Maximal independent schedules and exact diagonal-preserving lift of curvature."""
from event_partition import *
from sympy import symbols,expand,Poly,solve
def matrices():
    G,H,good,path,P=setup()
    allowed={0}
    for x in range(1,full+1):
        if x in good and all(x^(1<<j) in allowed and path(x,1<<j) for j in bits(x)):allowed.add(x)
    print('all-orders subsets',Counter(x.bit_count() for x in allowed),'invariant',[x for x in allowed if all(p[x]==x for p in P)])
    d,= [x for x in allowed if x.bit_count()==6]
    S,L=start();D=S[1];ms=L[1]
    print('six',bits(d))
    def webat(x):
        E=D.copy()
        for j in bits(x):
            E.update({k:ms[j].after[k] for k in ports if D[k]!=ms[j].after[k]})
        return E
    for x in [d,full^d,full]:
        print('endpoint symmetry',x,Counter((p[0][0]<10,p[0][1] in rot) for p in aut(D,webat(x))))
    xs=[x for x in range(4096) if not x&~d];idx={x:i for i,x in enumerate(xs)}
    E={x:webat(x) for x in xs}
    R={x:data(A) for x,A in E.items()}
    classes={0:1};fail=Counter()
    for x in xs:
        if not x:continue
        y=x^(x&-x);p=next(aut(E[y],S[classes[y]]))
        a=transport(E[x],p);j,=[m.dest for m in L[classes[y]] if m.after==a];classes[x]=j
    print('class counts',Counter(classes.values()))
    for j in sorted(set(classes.values())):
        sig=Counter(tuple(sorted(classes[x^(1<<k)] for k in bits(d))) for x in xs if classes[x]==j)
        print('class',j,'degree types',dict(sig))
        for x in xs:
            if classes[x]!=j:continue
            P0=next(aut(E[x],S[j]));neigh=[transport(E[x^(1<<k)],P0) for k in bits(d)]
            assert all(any(m.after==y for m in L[j]) for y in neigh)
            m=sum(all(transport(v,p) in neigh for v in neigh) for p in aut(S[j]))
            fail[j,autos[ids[j]],m]+=1
    print('class, symmetry order, preserves six-set',dict(fail))
    W=np.array([[(-1)**((x&s).bit_count()) for s in xs] for x in xs],dtype=np.int64)
    vals=np.array([[R[x][2],*R[x][1]] for x in xs],dtype=np.int64);coef=W@vals
    assert np.array_equal(W@coef,64*vals)
    print('ring Walsh',[(bits(x),int(z)) for x,z in zip(xs,coef[:,0]) if z],'/64')
    print('face Walsh',[(bits(x),dict(Counter(map(int,z)))) for x,z in zip(xs,coef[:,1:41]) if any(z)])
    print('common zero original',sum(not any(r[1:41]) for r in vals))
    t=symbols('t')
    den=Counter()
    for i,x in enumerate(xs):
        polys={sum(int(coef[j,k]*W[i,j])*t**y.bit_count() for j,y in enumerate(xs)) for k in range(1,41)}
        den[str(solve(list(polys),t))]+=1
    print('common diagonal-lift zeros t=sec(theta)',den)
    return xs,classes,W,coef,vals
if __name__=='__main__':matrices()
