from diagnose import *
from metrics import save
from collections import deque
def measure(path,details):
    K,ct,P,L,neck=scan(path)
    # Faces of an absent simplex. For each incident chamber, retain opposite vertex.
    dual=defaultdict(list)
    for w,(i,j) in P.items():
        a,b=tuple(sorted(w+(i,))),tuple(sorted(w+(j,)))
        dual[a].append((b,w));dual[b].append((a,w))
    spatial={w for w in P if not any(L[e] for e in C(w,2))}
    good=[];raw=0
    for F in neck:
        W=set(C(F,4))
        if not W<=spatial:continue
        raw+=1
        pos=set();neg=set()
        for w in W:
            for u in P[w]:
                l=set(L[x,u] for x in w)-{0}
                assert len(l)==1
                (pos if 1 in l else neg).add(tuple(sorted(w+(u,))))
        def side(start,local):
            seen={start};q=[start]
            for s in q:
                for b,w in dual[s]:
                    if b not in seen and w not in W and (not local or not set(w).isdisjoint(F)):
                        seen.add(b);q.append(b)
            return seen
        a=next(iter(pos))
        if len(side(a,False))!=len(K):continue
        plus=side(a,True)
        if pos<=plus and not plus&neg:good.append(F)
    # Greedy lower bound on simultaneous pairwise vertex-disjoint cuts.
    remaining=list(good);picked=[]
    while remaining:
        F=min(remaining,key=lambda f:(sum(not set(f).isdisjoint(g) for g in remaining),f))
        picked.append(F);remaining=[g for g in remaining if set(F).isdisjoint(g)]
    W=set(w for F in picked for w in C(F,4));seen=set();sizes=[]
    for s in K:
        if s in seen:continue
        q=[s];seen.add(s)
        for x in q:
            for b,w in dual[x]:
                if b not in seen and w not in W:seen.add(b);q.append(b)
        sizes.append(len(q))
    assert sum(sizes)==len(K)
    for F in picked:details.append(dict(stem=path.stem,mode=path.parent.name or 'turn',vertices=' '.join(map(str,F))))
    return dict(stem=path.stem,mode=path.parent.name or 'turn',pieces=len(K),spatial=len(spatial),raw=raw,verified=len(good),union=len({w for F in good for w in C(F,4)}),disjoint=len(picked),components=len(sizes),largest=max(sizes),sizes=' '.join(map(str,sorted(sizes))))
if __name__=='__main__':
    out=[];details=[]
    for prior in [True,False]:
        for r in [0,1]:
            for s in paths(16000,r):
                for m in [8000,16000]:
                    p=Path(f'{s}_{m}.txt')
                    out.append(measure(p if prior else Path(p.name),details))
                    row=out[-1]
                    print(row['stem'],*(row[k] for k in ['verified','disjoint','components','largest']),flush=True)
    save('seams.csv',out);save('witnesses.csv',details)
