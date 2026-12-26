"""One G1 sheet copied in direction 3. Exact finite incidence, cover and metric checks."""
from stair import e
from itertools import permutations,product,combinations
from collections import Counter,defaultdict
from math import prod
import json
from pathlib import Path
from datetime import datetime
import numpy as np
def post(x):return min(x[:3])>=0
def lift(x):return e(x,3) if x[3]>0 and post(x) else x
def fresh(x):return e(x,3)
def new(v):return v[3]==1 and post(v)
def plot(v):
    # Auxiliary doubled integer embedding for checking manifold boundaries only
    j=v[3]
    return v[:3]+(1 if new(v) else 2*(j-int(j>1 and post(v))),)
def prisms(x):
    if x[3]!=0:
        for p in permutations(range(4)):
            chain=[x]
            for i in p:chain.append(e(chain[-1],i))
            yield tuple(map(lift,chain))
    else:
        for p in permutations(range(3)):
            a=[x]
            for i in p:a.append(e(a[-1],i))
            c=[fresh(v) if post(v) else v for v in a]
            b=[lift(e(v,3)) for v in a]
            for i in range(4):
                if a[i]!=c[i]:yield tuple(a[:i+1]+c[i:])
                yield tuple(c[:i+1]+b[i:])
def covers(bounds):
    # Start directly from the graph recipe, independent of the triangulation.
    U=set(product(*[range(a,b+1) for a,b in bounds]))
    E=set()
    for x in U:
        for i in range(4):
            y=e(x,i)
            if y not in U:continue
            if x[3]==0 and post(x):
                if i==3:
                    E.add((lift(x),fresh(x)))
                    E.add((fresh(x),lift(y)))
                    continue
                E.add((fresh(x),fresh(y)))
            E.add((lift(x),lift(y)))
    return E
def reduce(edges):
    into=defaultdict(set);out=defaultdict(set)
    for x,y in edges:
        into[y].add(x);out[x].add(y)
    # Drop diagonals having a triangular factorization. Equality to prescribed
    # covers plus the lifted coordinates proves there is no further reduction.
    return {(x,y) for x,y in edges if not (out[x]&into[y])}
def det(A):
    return sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(len(A)),2))*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(len(A))))
def exact():
    rows=[]
    for k in range(1,6):
        # Delete k from 0..5. k=5 is the ordinary simplex.
        r=[i for i in range(6) if i!=k]
        gaps=np.diff(r).tolist()
        q=lambda d:12*d-2*d*d
        lengths=sorted(q(b-a) for a,b in combinations(r,2))
        assert lengths==[10]*4+[16]*4+[18]*2
        # The order starting just after the missing label is a Euclidean isometry.
        v=[(k+1+i)%6 for i in range(5)]
        assert all(q(abs(v[i]-v[j]))==q(j-i) for i,j in combinations(range(5),2))
        mat=lambda c:[[12*a*(i==j)-c*a*b for j,b in enumerate(gaps)] for i,a in enumerate(gaps)]
        de,dl=det(mat(2)),det(mat(4))
        assert de==6912 and dl==(-6912 if k==5 else -27648)
        rows.append(dict(ranks=r,det9E=de,det9L=dl))
    return rows
def check(bounds):
    flags=set()
    faces=defaultdict(list);count=Counter()
    for x in product(*[range(a,b) for a,b in bounds]):
        for f in prisms(x):
            assert f not in flags
            flags.add(f)
            steps=tuple(int(z) for z in np.diff(list(map(sum,f))))
            assert min(steps)>0 and sum(steps)<=5
            count[''.join(map(str,steps))]+=1
            for i in range(5):faces[f[:i]+f[i+1:]].append(f[i])
    def outer(f):
        return any(len(s:=set(p))==1 and next(iter(s)) in (a*w,b*w) for p,(a,b),w in zip(zip(*map(plot,f)),bounds,(1,1,1,2)))
    walls=Counter()
    for f,opp in faces.items():
        if outer(f):
            assert len(opp)==1
            walls['boundary']+=1
            continue
        assert len(opp)==2
        lo,hi=sum(f[0]),sum(f[-1])
        u,v=sorted(map(sum,opp))
        if hi-lo==3:
            assert u<lo and hi<v
            walls['null:before_after']+=1
        else:
            assert hi-lo in [4,5]
            walls['timelike:span'+str(hi-lo)]+=1
        # Both incident 4-simplices occupy opposite sides in the auxiliary chart.
        xyz=np.array([plot(p) for p in f+tuple(opp)])
        a=xyz[1:]-xyz[0]
        assert np.linalg.det(a[:4])*np.linalg.det(a[[0,1,2,4]])<0
    E={e for f in flags for e in combinations(f,2)}
    wanted=covers(bounds)
    actual=reduce(E)
    assert wanted==actual, (len(wanted-actual),len(actual-wanted))
    # For every two-tick primitive, rule out any pair of one-tick primitives.
    assert reduce(actual)==actual
    delay=Counter(sum(b)-sum(a) for a,b in actual)
    assert set(delay)<={1,2}
    n0=24*prod(b-a for a,b in bounds)
    return dict(bounds=bounds,copied=sum(map(new,{x for f in flags for x in f})),original_pieces=n0,pieces=len(flags),added=len(flags)-n0,types=dict(count),walls=dict(walls),covers=len(actual),delays=dict(delay),wrong_covers=0,folds=0)
if __name__=='__main__':
    rows=[check([(-s,s)]*4) for s in (1,2,3)]
    for bounds in [[(-2,0)]*3+[(-1,2)],[(0,2)]*3+[(-1,2)],[(-3,-1)]*3+[(-1,2)]]:
        rows.append(check(bounds))
    print(json.dumps(dict(metric=exact(),cases=rows)))
