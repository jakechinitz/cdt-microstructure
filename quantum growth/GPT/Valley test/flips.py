"""Enumerate one geometric bistellar move incident to at least one added event."""
from compare import *
def flips(st):
    w,Q,r=data(st)
    E=set(Q);links={tuple(sorted((i,j))) for (i,f),j in w.out.items() if j is not None}
    counts={k:collections.Counter(t for p in Q for t in itertools.combinations(p,k)) for k in [2,3,4]}
    domain=set()
    for p in Q:
        if any(any(w.id[v][1]) for v in p):domain.update(itertools.combinations(p,4))
    touch=collections.defaultdict(list)
    for p in Q:
        for q in itertools.combinations(p,4):
            if q in domain:touch[q].append(p)
    sets=sorted(set(tuple(sorted(set(v[0]+v[1]))) for v in touch.values() if len(v)==2))
    A=np.array(sets)
    D=np.stack([(-1)**j*det(w.X,np.delete(A,j,axis=1)) for j in range(6)],1)
    candidates=[]
    for U,sg in zip(sets,D):
        if abs(sg).min()<1.e-7:continue
        cells=[U[:j]+U[j+1:] for j in range(6)]
        inside=np.array([p in E for p in cells])
        if sum(inside) not in (2,3,4):continue
        if not (np.array_equal(inside,sg>0) or np.array_equal(inside,sg<0)):continue
        I=tuple(x for x,b in zip(U,inside) if b)
        J=tuple(x for x,b in zip(U,inside) if not b)
        if counts[len(I)][I] or counts[len(J)][J]!=len(I) or J in links:continue
        minus=[p for p,b in zip(cells,inside) if b]
        plus=[p for p,b in zip(cells,inside) if not b]
        candidates.append((minus,plus))
    checks=sorted(set(p for _,b in candidates for p in b))
    g,l=w.isok(checks)
    ok=set(s for s,b in zip(checks,g&l) if b)
    rows=[]
    for minus,plus in candidates:
        if not set(plus)<=ok:continue
        B,X,s=measures(w,minus);C,Y,t=measures(w,plus)
        assert B==C and X==Y
        rows.append(dict(mesh=st,removed=minus,added=plus,dC=t['total']-s['total'],dV=t['volume']-s['volume'],size=len(minus)))
    print(st,len(sets),len(rows),flush=True)
    for j in (2,3,4):
        v=[r['dC'] for r in rows if r['size']==j]
        if v:print(j,len(v),np.round([min(v),max(v)],5),flush=True)
    return rows
if __name__=='__main__':
    for code in sys.argv[1:]:
        st=code+'_1.15_1.95_0_3.4'
        rows=flips(st)
        with open('edits'+code+'.json','x') as f:json.dump(rows,f)
