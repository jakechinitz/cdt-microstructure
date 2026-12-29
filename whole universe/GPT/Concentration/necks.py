from diagnose import *
from itertools import permutations
def classify(p):
    K,ct,P,L,neck=scan(p)
    dual=defaultdict(set)
    for w,(i,j) in P.items():
        a,b=sorted(w+(i,)),sorted(w+(j,))
        dual[tuple(a)].add(tuple(b));dual[tuple(b)].add(tuple(a))
    stats=Counter()
    for face in neck:
        walls=set(C(face,4))
        w=face[:4];s=tuple(sorted(w+(min(P[w]),)))
        q=[s];seen={s}
        for u in q:
            for v in dual[u]:
                if v not in seen and tuple(sorted(set(u)&set(v))) not in walls:
                    seen.add(v);q.append(v)
        sep=len(seen)<len(K)
        kind=sum(L[e]!=0 for e in C(face,2))
        stats[(kind,sep)]+=1
    print(p.stem,stats)
if __name__=='__main__':
    for stem in paths(32000,0):
        for m in [16000,32000]:classify(Path(str(stem)+f'_{m}.txt'))
