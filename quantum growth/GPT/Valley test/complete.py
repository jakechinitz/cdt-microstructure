from skeleton import *
from scipy.special import logsumexp
def components(clauses,needed,fix,dead,U):
    # Connect undecided cells whenever the same constraint contains them.
    # Each component can then be solved independently.
    clauses2=[]
    for a,b in clauses:
        if (a | (b or set()))&U:
            clauses2.append((a-dead,None if b is None else b-dead))
    needs2=[a&U for a in needed if not a&fix]
    sets=[(a|(b or set()))&U for a,b in clauses2]+needs2
    groups=[{u} for u in U]
    for ids in sets:
        keep=[g for g in groups if not g&ids]
        keep.append(set.union(*(g for g in groups if g&ids)))
        groups=keep
    return [(g,[(a,b) for a,b in clauses2 if (a|(b or set()))&g],[a for a in needs2 if a&g]) for g in groups]
def solutions(group,clauses,needed,fix):
    def rec(on,off):
        while True:
            size=len(on)+len(off)
            for a,b in clauses:
                for x,y in ([(a,b),(b,a)] if b!=None else [(a,b)]):
                    pos=x&on
                    if pos:
                        if len(pos)>1:return
                        off.update(x-pos)
                    avail=x-off
                    if y==None or y&on:
                        if not avail:return
                        if len(avail)==1:on.update(avail)
                    elif not avail:off.update(y)
            for a in needed:
                if a&on:continue
                avail=a-off
                if not avail:return
                if len(avail)==1:on.update(avail)
            if on&off:return
            if size==len(on)+len(off):break
        remain=group-on-off
        if not remain:
            yield on&group
            return
        i=min(remain)
        yield from rec(on|{i},off.copy())
        yield from rec(on.copy(),off|{i})
    return list(rec(set(fix),set()))
def calculate(code,seed,R=3.4,rad=1.15,cut=1.95):
    name=f'{code}_{rad}_{cut}_{seed}_{R}'
    w,Q,r=data(name)
    C=candidates(w,Q)
    clauses,needed,fix,dead,U=wallfilter(w,Q,C)
    assert len(Q)==len(set(Q))
    groups=components(clauses,needed,fix,dead,U)
    base={i for i,c in enumerate(C) if c in setQ} if (setQ:=set(Q)) else set()
    print(name,len(C),'components',list(map(lambda x:len(x[0]),groups)),flush=True)
    records=[]
    for j,(g,c,n) in enumerate(groups):
        opt=solutions(g,c,n,fix)
        assert (g&base) in opt
        print(j,len(opt),flush=True)
        if len(opt)==1:continue
        local=[]
        ref=[C[i] for i in sorted(g&base)]
        ori=abs(det(w.X,ref)).sum()
        B,L,metric=measures(w,ref)
        for ids in opt:
            patch=[C[i] for i in sorted(ids)]
            assert abs(abs(det(w.X,patch)).sum()-ori)<1e-7
            D,E,alternative=measures(w,patch)
            assert D==B and E==L,(len(D^B),len(set(E)^set(L)))
            if alternative['disjoint_rings']!=metric['disjoint_rings']:
                print('local rings',alternative['disjoint_rings'],metric['disjoint_rings'])
            local.append(dict(Q=patch,dC=alternative['total']-metric['total'],dV=alternative['volume']-metric['volume']))
        records.append(dict(reference=ref,options=local))
    rebuilt=set(Q)
    for comp in records:
        rebuilt.difference_update(comp['reference'])
        rebuilt.update(comp['options'][-1]['Q'])
    full=list(rebuilt)
    z=verify(w,Q,full)
    a,b,v=measures(w,full)
    assert v['disjoint_rings']==0
    assert abs(v['total']-r['total']-sum(g['options'][-1]['dC'] for g in records))<1.e-7
    assert abs(v['volume']-r['volume']-sum(g['options'][-1]['dV'] for g in records))<1.e-7
    with open('sets/'+name+'.json','x') as f:
        json.dump(dict(name=name,base=r,candidates=len(C),fixed=len(fix),components=records),f)
if __name__=='__main__':
    for q in sys.argv[1:]:
        a,b,*extra=q.split('_')
        calculate(a,int(b),*map(float,extra))
