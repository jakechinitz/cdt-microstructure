"""Closed combinatorial 4-manifolds only. Check topology separately.
Cells are sorted 5-tuples of distinct vertex IDs. T is a set of sorted timelike pairs.
alpha=1 or 7, in spacelike squared units. No coordinate times required.
"""
from itertools import combinations as pairs_of
from collections import defaultdict,Counter
from functools import lru_cache

def edges(s):return pairs_of(s,2)
def edge(i,j):return (i,j) if i<j else (j,i)
def components(vertices,es):
    a={v:set() for v in vertices}
    for i,j in es:a[i].add(j);a[j].add(i)
    result=[]
    while a:
        q=[next(iter(a))];c=set()
        while q:
            i=q.pop()
            if i in a:
                c.add(i);q.extend(a.pop(i))
        result.append(c)
    return result

def split(s,T):
    # A and B are the sides of the nontrivial timelike component.
    e=[ij for ij in edges(s) if ij in T]
    if not e:return None
    i,j=e[0]
    A={v for v in s if v!=j and edge(j,v) in T}
    B={v for v in s if v!=i and edge(i,v) in T}
    if A&B or len(A)*len(B)!=len(e) or any(edge(u,v) not in T for u in A for v in B):return None
    return {i:1 if i in A else -1 if i in B else 0 for i in s}

def orientation(cells,T,alpha):
    flags={};walls=defaultdict(list);dual=defaultdict(list)
    for s in cells:
        d=split(s,T)
        if d is None or (alpha==7 and 0 in d.values()):return 'type',s
        flags[s]=d
        for w in pairs_of(s,4):walls[w].append(s)
    for w,star in walls.items():
        if len(star)!=2:return 'wall',w
        s,t=star
        i=next((a for a,b in edges(w) if (a,b) in T),None)
        if i is not None:k=flags[s][i]*flags[t][i] # same time direction across timelike wall
        else:
            u=next(x for x in s if x not in w);v=next(x for x in t if x not in w)
            k=-flags[s][u]*flags[t][v] # opposite sides of a spacelike wall
        assert k in (-1,1)
        dual[s].append((t,k));dual[t].append((s,k))
    phase={}
    for root in cells:
        if root in phase:continue
        phase[root]=1;q=[root]
        while q:
            s=q.pop()
            for t,k in dual[s]:
                x=phase[s]*k
                if t not in phase:phase[t]=x;q.append(t)
                elif phase[t]!=x:return 'time_orientation',t
    signed={}
    for s,d in flags.items():
        for i,j in edges(s):
            if (i,j) in T:
                a=d[i]*phase[s]
                if signed.setdefault((i,j),a)!=a:return 'edge_orientation',(i,j)
    return 'ok',signed

def normal_test(F,link,T):
    # Link must already be a PL sphere. Colour its vertices by their normal type.
    vv={v for a in link for v in a}
    red={v for v in vv if any(edge(v,i) in T for i in F)}
    if len(F)==3:
        return sum((i in red)!=(j in red) for i,j in link)==4
    es={ij for c in link for ij in edges(c)}
    rr=components(red,((i,j) for i,j in es if i in red and j in red))
    if len(rr)!=2:return False
    if len(components(vv-red,((i,j) for i,j in es if i not in red and j not in red)))!=1:return False
    # Midpoint contours are curves (edge test) or closed surfaces (vertex test).
    cross={(i,j) for i,j in es if (i in red)!=(j in red)}
    arcs=set();polys=[]
    for c in link:
        cutters=[e for e in edges(c) if e in cross]
        if cutters and len(F)==1:polys.append(cutters[0])
        for tri in pairs_of(c,3):
            a=tuple(e for e in edges(tri) if e in cross)
            if a:arcs.add(a)
    surf=components(cross,arcs)
    if len(surf)!=2:return False
    if len(F)==1:
        for H in surf:
            if len(H)-sum(i in H for i,j in arcs)+sum(i in H for i in polys)!=2:return False
    return True

def check(cells,T,alpha=1,dirty=None):
    # Dirty = vertices, edges and triangles (tuples) from all old/new simplices
    # involved in a move, or None for all. Always check time orientation globally.
    if alpha not in (1,7):raise ValueError('Unverified ratio')
    if not T<={e for s in cells for e in edges(s)}:return 'orphan',None
    tag,val=orientation(cells,T,alpha)
    if tag!='ok':return tag,val
    stars=defaultdict(list)
    for s in cells:
        for k in (3,2,1):
            for f in pairs_of(s,k):
                if dirty is not None and f not in dirty:continue
                if any(e in T for e in edges(f)):continue
                stars[f].append(tuple(i for i in s if i not in f))
    for k in (3,2,1):
        for f,link in stars.items():
            if len(f)==k and not normal_test(f,link,T):return ('','vertex','edge','triangle')[k],f
    return 'ok',val

def dirty_faces(changed):
    return {f for s in changed for k in (1,2,3) for f in pairs_of(s,k)}

def clock_defects(cells,d):
    # Oriented increments on ordered edges. A zero curl permits local integer times.
    return {f for s in cells for f in pairs_of(s,3) for i,j,k in [f]
            if d.get((i,j),0)+d.get((j,k),0)!=d.get((i,k),0)}

def seed(nt=4):
    # Boundary of a 4-simplex times a circle. The staircase product is a closed PL 4-manifold.
    assert nt>=3
    cells=set()
    for t in range(nt):
        for s in pairs_of(range(5),4):
            for i in range(4):
                cells.add(tuple(sorted([5*t+j for j in s[:i+1]]+[5*((t+1)%nt)+j for j in s[i:]])))
    T={(i,j) for s in cells for i,j in edges(s) if i//5!=j//5}
    return cells,T
