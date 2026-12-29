# Discrete intersection number of one turn with the oriented spatial tetrahedra.
from collections import defaultdict,Counter
from pathlib import Path
from itertools import combinations as C
from math import gcd
def degree(rows):
    adj=[[] for z in rows]
    walls={};faces=Counter()
    for i,r in enumerate(rows):
        v=r[:5];t=r[5:]
        sign=[0]*5
        for (a,b),z in zip(C(range(5),2),t):
            if z:
                assert sign[a] in (0,-z) and sign[b] in (0,z)
                sign[a]=-z;sign[b]=z
        assert -1 in sign and 1 in sign
        for k in range(5):
            # If k alone has its sign, the opposite wall is spatial.
            s=sign[k] if sign[k] and sign.count(sign[k])==1 else 0
            w=tuple(sorted(v[:k]+v[k+1:]))
            if w in walls:
                j,x=walls.pop(w)
                assert x==-s
                if s:faces.update(C(w,3))
                adj[i].append((j,s));adj[j].append((i,-s))
            else:walls[w]=(i,s)
    assert not walls and set(faces.values())=={2}
    h={0:0};q=[0];p=0
    for i in q:
        for j,s in adj[i]:
            t=h[i]+s
            if j in h:p=gcd(p,t-h[j])
            else:h[j]=t;q.append(j)
    assert len(q)==len(rows)
    return p
def filedegree(fn):
    return degree([tuple(map(int,r.split())) for r in Path(fn).read_text().splitlines()])
if __name__=='__main__':
    for p in sorted(list(Path().glob('pair_*.txt'))+list(Path().glob('s_*_*.txt'))):
        print(p,filedegree(p))
