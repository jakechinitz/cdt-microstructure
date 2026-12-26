"""Independent integer certificate checker and fixed-endpoint diagnostic.
No SVD or polynomial elimination. Read only.
"""
from beginning_audit import *
from itertools import combinations
import json
from pathlib import Path
def witness_table():
    cert=json.loads(Path('face_witnesses.json').read_text())
    blocked=set()
    for k,row in cert.items():
        i=int(k)
        s={**M,**B}[row['key']]
        assert ids[i]==row['key']
        W=web(s)
        V,_,_,_=quotient(W)
        slot=[V((c,r)) for c in range(len(s)//2) for r in range(10)]
        distinct=list(dict.fromkeys(slot))
        v=row['weights']
        assert len(distinct)==len(v)
        val=dict(zip(distinct,v))
        assert all(sum(val[V((a,r))] for r in F[p])==0 for a,p in s)
        t=Counter(slot[j] for j in range(len(slot)) if j%10<4)
        assert sum((4-t[p])*val[p] for p in distinct)==2*row['dot']!=0
        blocked.add(i)
    return blocked
def nonzero_minor(cols):
    n=len(cols)
    def det(A):
        if len(A)==1:return A[0][0]
        return sum((-1)**j*a*det([b[:j]+b[j+1:] for b in A[1:]]) for j,a in enumerate(A[0]) if a)
    for rows in combinations(range(len(cols[0])),n):
        d=det([[v[r] for r in rows] for v in cols])
        if d:return rows,d
    raise AssertionError
def test():
    blocked=witness_table()
    assert len(blocked)==155
    print('Verified integer witnesses for',len(blocked),'webs')
    for i in (2,3):
        s=M[ids[i]]
        _,_,faces,_=point(web(s))
        fc=dict(zip(s,faces))
        assert i in blocked and ids[i] not in entry
        assert len(up[ids[i]])==120 and all(ix[j] in blocked for k,r,j in up[ids[i]])
        cols=[]
        pts=list(dict.fromkeys(p for f in faces for p in sorted(f)))
        for m,j in swaps[ids[i]]:
            if ix[j] in blocked:continue
            assert j==en
            cols.append([int(p in fc[m[:2]])+int(p in fc[m[2:4]]) for p in pts])
        rows,d=nonzero_minor(cols)
        print('web',i,'independent swaps',len(cols),'minor rows',rows,'det',d)
    assert len(U[start])==60 and all(j==en for k,r,j in U[start])
    edges=[{m[:2],m[2:4]} for m,j in swaps[en]]
    print('direct joined class',en,'swaps',len(edges),'targets',Counter(ix[j] for m,j in swaps[en]))
    assert set(ix[j] for m,j in swaps[en])=={2,3}
    # A committed edge is immovable in this diagnostic. Each surviving
    # outgoing swap carries the untouched occupied edges injectively.
    vertices=sorted(set.union(*edges))
    print('faces used as cuts',len(vertices),'of',len(M[en]),'max swaps prevented by one locked face',max(sum(f in e for e in edges) for f in vertices))
    def covers(left):
        if not left:
            yield frozenset()
            return
        for x in left[0]:
            for r in covers([e for e in left if x not in e]):yield r|{x}
    cv=set(covers(edges))
    mn=min(map(len,cv))
    print('minimum face cover of all exits',mn,'number of minimum covers',sum(len(c)==mn for c in cv))
    print('one minimum cover',sorted(next(c for c in cv if len(c)==mn)))
    print('exit pairs', [sorted(e) for e in edges])
if __name__=='__main__':test()
