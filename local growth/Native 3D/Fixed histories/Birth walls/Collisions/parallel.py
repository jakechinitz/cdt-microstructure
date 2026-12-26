"""Time constraints for parallel G1 insertions on distinct old levels.
Vertices are (x0,x1,x2,h,layer), with layer=1 denoting the copy.
No dependency on previous runs.
"""
from itertools import product,permutations,combinations
from collections import Counter,defaultdict,deque
from math import prod
from functools import lru_cache
import json
axes=range(4)
def step(x,i):
    return x[:i]+(x[i]+1,)+x[i+1:]
def inside(x,b):return all(a<=y<=z for y,(a,z) in zip(x,b))
def make(b,origins):
    points=list(product(*[range(a,z+1) for a,z in b]))
    old={x+(0,) for x in points}
    copied={x for x in points if x[3] in origins and all(v>=u for v,u in zip(x,origins[x[3]]))}
    assert all(h<b[3][1] for h in origins)
    V=old|{x+(1,) for x in copied}
    E=set()
    for v in V:
        x=v[:4]
        for k in axes:
            w=step(x,k)
            if k==3:
                y=x+(1,) if x in copied and not v[4] else w+(0,)
            else:y=w+(v[4],)
            if y in V:E.add((v,y))
            else:assert not inside(w,b)
    return points,V,E,copied
def flags(points,b,copied):
    # Each tangential column is the union of the two possibly collapsed prisms.
    for x in points:
        if any(i==hi for i,(_,hi) in zip(x,b)):continue
        for p in permutations(range(3)):
            s=[x]
            for i in p:s.append(step(s[-1],i))
            a=[v+(0,) for v in s]
            c=[v+(int(v in copied),) for v in s]
            d=[step(v,3)+(0,) for v in s]
            for i in axes:
                if a[i]!=c[i]:yield tuple(a[:i+1]+c[i:])
                yield tuple(c[:i+1]+d[i:])
def early(v):return sum(v)
def minimal(V,E,F):
    # T(b) >= T(a)+1 on every arrow, T(a) >= T(b)-5 on each flag's extremes.
    nxt=defaultdict(set)
    for a,w in E:nxt[a].add((w,1))
    for f in F:nxt[f[-1]].add((f[0],-5))
    d={v:early(v) for v in V}
    q=deque(sorted(V,key=early));pending=set(q)
    while q:
        a=q.popleft();pending.remove(a)
        for w,k in nxt[a]:
            z=d[a]+k
            if d[w]<z:
                d[w]=z
                if z-early(w)>len(V):raise ValueError("positive cycle")
                if w not in pending:q.append(w);pending.add(w)
    return d
def aligned(v,n):
    x,y,z,h,s=v
    return sum(v)+min(max(0,h),max(0,n+min(x,y,z)),n)
def pos(v):return v[:3]+(2*v[3]+v[4],)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
@lru_cache(None)
def det(A):
    return sum((-1)**sum(p[i]>p[j] for i,j in combinations(axes,2))*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(axes))
def sign(f):
    return det(tuple(sub(pos(w),pos(f[0])) for w in f[1:]))
def audit(b,V,E,F,T):
    assert len(F)==len(set(F))
    assert set().union(*map(set,F))==V
    assert all(T[y]>T[x] for x,y in E)
    faces=defaultdict(list);edges=set();types=Counter()
    vol=0
    for f in F:
        v=sign(f)
        assert v
        vol+=abs(v)
        gaps=tuple(T[w]-T[u] for u,w in zip(f,f[1:]))
        assert min(gaps)>=1 and sum(gaps)<=5
        types[''.join(map(str,gaps))]+=1
        edges.update(combinations(f,2))
        for j in range(5):faces[f[:j]+f[j+1:]].append(f[j])
    assert vol==48*prod(hi-lo for lo,hi in b)
    out=defaultdict(set);into=defaultdict(set)
    for x,y in edges:out[x].add(y);into[y].add(x)
    assert {(x,y) for x,y in edges if not (out[x]&into[y])}==E
    assert all(sum(x<hi for x,(_,hi) in zip(v,b))+(v[4] and v[3]==b[-1][1])==len([w for w in out[v] if (v,w) in E]) for v in V)
    walls=Counter()
    for f,u in faces.items():
        outside=any(len(set(vals))==1 and vals[0] in (lo*m,hi*m) for vals,(lo,hi),m in zip(zip(*map(pos,f)),b,(1,1,1,2)))
        if outside:
            assert len(u)==1
            continue
        assert len(u)==2 and sign(f+(u[0],))*sign(f+(u[1],))<0
        lo=T[f[0]];hi=T[f[-1]]
        if hi-lo==3:
            a,c=sorted(T[x] for x in u)
            assert a<lo and hi<c
            walls['null']+=1
        else:
            assert 4<=hi-lo<=5
            walls['timelike']+=1
    return dict(events=len(V),arrows=len(E),pieces=len(F),types=dict(types),walls=dict(walls),folds=0,changed_arrows=0)
def trial(b,origins,check=True):
    points,V,E,copied=make(b,origins)
    F=list(flags(points,b,copied))
    n=len(origins)
    simple={v:early(v)+sum(h<v[3] and all(x>=u for x,u in zip(v,p)) for h,p in origins.items()) for v in V}
    assert all(simple[w]>simple[x] for x,w in E)
    T=minimal(V,E,F)
    assert all(T[v]>=simple[v] for v in V)
    if origins=={i:(0,0,0) for i in range(n)}:
        assert all(T[v]==aligned(v,n) for v in V)
    retimed=[v for v in V if T[v]>simple[v]]
    # The cover-only problem omits constraints on longer simplex diagonals
    result=dict(bounds=b,origins=origins,copies=len(copied),naive_max_step=max(simple[w]-simple[v] for v,w in E),naive_bad_flags=sum(simple[f[-1]]-simple[f[0]]>5 for f in F),retimed=len(retimed),first_retimed=min([simple[v] for v in retimed],default=None),max_change=max(T[v]-simple[v] for v in V),max_step=max(T[w]-T[v] for v,w in E))
    if check:result.update(audit(b,V,E,F,T))
    return result
if __name__=='__main__':
    for n in (0,1,2,3,4,6):
        b=[(-max(2,n),2)]*3+[(-1,n+1)]
        print(json.dumps(trial(b,{j:(0,0,0) for j in range(n)})),flush=True)
