"""Rule: strict embedded cages, four distinct neighbors, connected torus.
Test EVERY one- and two-bond change (fixed ports) from the two printed endpoints
and flat. A change includes a turn. No sufficiency claim for Betti tests.
Run python -B slide_minimum.py in this folder.
"""
from renew import flat,insert
from transition import G,describe,automorphisms,compose
from geometry import rot,F,quotient,bond,analyse,betti,DS
from itertools import combinations,product
from functools import lru_cache
from collections import defaultdict,Counter
assert __debug__

@lru_cache(None)
def options(r,s):
    return tuple(g for g in rot if g[r]==s)

def moves(w,k,l):
    a,r,b,s,_=e=w[k]
    c,u,d,v,_=f=w[l]
    for i,j in product(options(r,s),options(u,v)):
        if i!=G(e) and j!=G(f): yield bond(a,r,b,i),bond(c,u,d,j)
    for i,j in product(options(r,v),options(u,s)):
        yield bond(a,r,d,i),bond(c,u,b,j)

def support(w):
    V=quotient(w)[0]
    links=defaultdict(list)
    faces=[]
    for k,(a,r,b,s,t) in enumerate(w):
        pts=set()
        for x,y in zip(F[r],t):
            x,y=(a,x),(b,y)
            z=V(x)
            pts.add(z)
            links[z].append((k,x,y))
        assert len(pts)==6
        faces.append(pts)
    # The boundary triangulation link of every vertex stays connected
    # after deletion of any SINGLE link edge.
    for edges in links.values():
        nodes={x for k,a,b in edges for x in (a,b)}
        assert len({a for a,x in nodes})==len(nodes)
        for cut in {k for k,a,b in edges}:
            d=DS()
            for k,x,y in edges:
                if k!=cut:d.join(x,y)
            assert len({d(x) for x in nodes})==1
    return faces,links

def local_embedding(w,faces,links,k,l):
    # Solve the actual quotient only on the old vertex classes incident
    # on the cuts. Every possible new identification is internal to this set.
    d=DS()
    nodes=set()
    for z in faces[k]|faces[l]:
        for idx,x,y in links[z]:
            nodes.update((x,y))
            if idx!=k and idx!=l:d.join(x,y)
    classes={x:d(x) for x in nodes}
    masks=defaultdict(int)
    for (cell,p),root in classes.items():
        assert not masks[root]&(1<<cell)
        masks[root]|=1<<cell
    def embedded(pair):
        bits=masks.copy()
        merge=DS()
        for a,r,b,s,t in pair:
            for x,y in zip(F[r],t):
                i,j=merge(classes[a,x]),merge(classes[b,y])
                if i==j:continue
                if bits[i]&bits[j]:return False
                merge.join(i,j)
                bits[j]|=bits[i]
        return True
    return embedded

def audit(w):
    N=len(w)//2
    faces,links=support(w)
    neighbors={(a,b) for a,r,b,s,t in w}
    assert len(neighbors)==len(w)
    assert all(betti(w,p)==3 for p in [2,3])
    total=Counter()
    total['single turns pinch']=2*len(w)
    survivors=[]
    for k,l in combinations(range(len(w)),2):
        if not faces[k]&faces[l]:
            # Two disjoint disc neighborhoods. See the topology proof in the note.
            total['disjoint double turns pinch']+=4
            total['disjoint cross gluings excluded']+=9
            continue
        embedded=local_embedding(w,faces,links,k,l)
        old={(w[k][0],w[k][2]),(w[l][0],w[l][2])}
        for pair in moves(w,k,l):
            if any((a,b) in neighbors and (a,b) not in old for a,r,b,s,t in pair):
                total['repeated neighbor']+=1
                continue
            if not embedded(pair):
                total['incident pinch']+=1
                continue
            u=list(w)
            u[k],u[l]=pair
            # Test connectivity before the connected-complex checks.
            tree=DS()
            for a,r,b,s,t in u:tree.join(a,b)
            if len({tree(x) for x in range(N)})!=1:
                total['disconnected']+=1
                continue
            nv,h,L,pf,pc=analyse(u)
            assert not pf and not pc
            if set(L)!={4}:total['bad link']+=1
            elif betti(u,2)!=3:total['b1 mod2']+=1
            elif betti(u,3)!=3:total['b1 mod3']+=1
            else:
                total['inspect']+=1
                survivors.append((k,l,pair,h))
    assert sum(total.values())==2*len(w)+13*len(w)*(len(w)-1)//2
    print(N,'bonds',len(w),'tested',sum(total.values()),dict(total),flush=True)
    return survivors

def meet(w,k,l):
    V,E,_,_=quotient(w)
    def rim(e):
        a,r,*_=e
        vertices={V((a,x)) for x in F[r]}
        edges={E((a,tuple(sorted((x,F[r][i-1]))))):(V((a,x)),V((a,F[r][i-1]))) for i,x in enumerate(F[r])}
        assert len(vertices)==len(edges)==6
        return vertices,edges
    A,ea=rim(w[k]);B,eb=rim(w[l])
    pts=A&B
    arcs=ea.keys()&eb.keys()
    d=DS()
    for z in arcs:
        assert set(ea[z])==set(eb[z])
        d.join(*ea[z])
    return len(pts),len(arcs),len({d(x) for x in pts})

def changed(w,item):
    k,l,pair,h=item
    u=list(w)
    u[k],u[l]=pair
    return u

def summary(w,survivors):
    res=Counter()
    for item in survivors:
        k,l,pair,h=item
        u=changed(w,item)
        res[meet(w,k,l),meet(u,k,l),sum(h.values()),w[k][2]==pair[0][2]]+=1
    for key,n in res.items():print('type',key,n)

def example():
    b=flat()
    h=insert(b,b[0])
    left=insert(h,next(x for x in h if x[:2]==(0,1)))
    right=insert(h,next(x for x in h if x[:2]==(1,0)))
    return b,h,left,right

if __name__=='__main__':
    b,h,L,R=example()
    for x,y in ((L,R),(R,L)):
        print('state',analyse(x),'exclusive bonds',list(map(describe,sorted(set(x)-set(y)))))
    for w in (b,h,L,R):
        summary(w,audit(w))
