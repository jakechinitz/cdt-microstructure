"""One copied event on the infinite grid, with three sideways merges.
Only the block [-1,1]^4 needs retriangulation. Integer determinants."""
from itertools import product,permutations,combinations
from collections import Counter,defaultdict
from functools import lru_cache
import json
Z=(0,0,0,0);W=(.5,0,0,0);P=list(permutations(range(4)))
def step(x,i):
    y=list(x);y[i]+=1;return tuple(y)
def out(x,i):
    if x==Z and i==0:return W
    if x==W:return step(Z,i)
    return step(x,i)
def clock(x):
    if x==W:return 1
    return sum(x)+int(min(x)>=0 and x!=Z)
def sign(p):
    return (-1)**sum(a>b for a,b in combinations(p,2))
def det(M):
    from math import prod
    return sum(sign(p)*prod(M[i][j] for i,j in enumerate(p)) for p in P)
def patch(copied):
    for b in product((-1,0),repeat=4):
        cut=copied and b[0]==0
        for layer in range(1+cut):
            def node(s):
                if not cut:return s
                if s==step(Z,0):return W
                return (int(s[0]==2),)+s[1:]
            for p in P:
                a=(b[0]+layer,)+b[1:];v=[node(a)]
                for i in p:
                    a=step(a,i);v.append(node(a))
                if len(set(v))==5:yield tuple(v),sign(p)
def check(T):
    walls=defaultdict(list);vol=0
    for v,sg in T:
        assert all(clock(a)<clock(b) for a,b in zip(v,v[1:]))
        d=sg*det([[int(2*(b[i]-v[0][i])) for i in range(4)] for b in v[1:]])
        assert d>0;vol+=d
        for k in range(5):walls[v[:k]+v[k+1:]].append(sg*(-1)**k)
    assert all(len(s)==1 or len(s)==2 and sum(s)==0 for s in walls.values())
    return {k:s[0] for k,s in walls.items() if len(s)==1},vol,len(walls)
@lru_cache(None)
def path(a,b):
    q={(a,Z)}
    for h in range(1,clock(b)-clock(a)+1):
        q={(out(x,i),step(n,i)) for x,n in q for i in range(4) if clock(out(x,i))<=clock(b)}
        counts={n for x,n in q if x==b}
        if counts:
            assert len(counts)==1
            return 3*(4*sum(j*j for j in counts.pop())-h*h) # nine times squared displacement
    raise ValueError((a,b))
def metric(v):
    # Twice the Gram matrix of edges from the first vertex, units 1/9
    import numpy as np
    for sig in (1,-1,0):
        d=np.zeros((5,5),dtype=int)
        for i,j in combinations(range(5),2):
            a,b=v[i],v[j];d[i,j]=d[j,i]=path(a,b)+sig*(clock(a)-clock(b))**2
        g=d[0,1:,None]+d[0,None,1:]-d[1:,1:]
        if sig==0:
            return det(g)==0 and np.linalg.eigvalsh(g).min()>-1.e-8
        assert sig*det(g)>0
        e=np.linalg.eigvalsh(g)
        assert (e>1.e-8).sum()==(4 if sig==1 else 3)
def twin():
    # Two consecutive transitions with four named one-tick channels per source.
    # Split the central event into twins and distribute the four incoming arrows.
    n=4;A=list(product(range(n),repeat=3));origin=A[0];duplicate=(-1,-1,-1)
    def dest(x,i):
        if x==duplicate:x=origin
        return tuple((a+(j==i))%n for j,a in enumerate(x))
    left={(x,i):dest(x,i) for x in A for i in range(4)}
    right={(x,i):dest(x,i) for x in A+[duplicate] for i in range(4)}
    for x,i in left:
        if left[x,i]==origin and i<2:left[x,i]=duplicate
    result=[]
    for src,arrows in [(A,left),(A+[duplicate],right)]:
        assert all(len({arrows[x,i] for i in range(4)})==4 for x in src)
        result.append(dict(channels=len(arrows),received=dict(Counter(Counter(arrows.values()).values()))))
    return result
def local_rule():
    # Test all pairs of four-dimensional slot boxes of heights 0,1,2.
    # Only the three transverse heights affect injectivity as we cross axis 3.
    count=fail=0
    for a,b in product(product(range(3),repeat=3),repeat=2):
        u=list(product(*(range(j+1) for j in a)))
        def landing(x):return tuple(min(i,j) for i,j in zip(x,b))
        injective=len(set(map(landing,u)))==len(u)
        redundant=any(landing(x)==landing(step(x,i)) for x in u for i in range(3) if x[i]<a[i])
        holds=all(i<=j for i,j in zip(a,b))
        assert injective==holds and redundant!=holds
        count+=1;fail+=int(not holds)
    return dict(height_pairs=count,merging=fail,injective=count-fail)
def run():
    before=list(patch(False));after=list(patch(True))
    a,d,_=check(before);b,e,n=check(after);assert a==b and d==e
    edges={ab for v,_ in after for ab in combinations(v,2)}
    no_projection=sum(not metric(v) for v,_ in after)
    for x in [W,Z]:
        assert len({out(x,i) for i in range(4)})==4
        assert all((x,out(x,i)) in edges for i in range(4))
    # All arrow endpoints except these are unchanged.
    assert out(Z,0)==W and out(W,0)==step(Z,0)
    assert all(out(Z,i)==out(W,i) for i in (1,2,3))
    sides=defaultdict(list);consecutive=defaultdict(set)
    for v,_ in after:
        for i in range(5):sides[v[:i]+v[i+1:]].append(clock(v[i]))
        for u,x in zip(v,v[1:]):consecutive[u].add(x)
    short=[(f,q) for f,q in sides.items() if len(q)==2 and clock(f[-1])-clock(f[0])==3]
    folds=sum(not(min(q)<clock(f[0]) and max(q)>clock(f[-1])) for f,q in short)
    assert folds==0
    assert consecutive[Z]=={W,*(step(Z,i) for i in (1,2,3))}
    assert consecutive[W]=={step(Z,i) for i in range(4)}
    assert all((Z,step(Z,i)) in edges for i in range(4) if i)
    assert all((W,step(Z,i)) in edges for i in range(4) if i)
    return dict(original=len(before),filled=len(after),boundary_walls=len(b),interior_walls=n-len(b),
        new_event=[1,4],three_receivers=[[5,4]]*3,
        excess_after_birth=3,excess_after_receivers=0,
        delayed_arrows_from_origin=sum(clock(out(Z,i))>1 for i in range(4)),
        primitive_outputs_at_origin=1,consecutive_at_origin=len(consecutive[Z]),
        short_walls=len(short),folds=folds,geometrically_checked=len(after),edges=len(edges),
        no_3d_projection=no_projection,graph_only_twin=twin(),slot_rule=local_rule())
if __name__=='__main__':print(json.dumps(run(),indent=1))
