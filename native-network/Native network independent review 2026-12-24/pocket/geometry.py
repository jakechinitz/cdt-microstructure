"""Independent face, edge, link and dual group audit. Python 3.10+, no dependencies."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import re

assert __debug__, "run without -O"
moves = Path(__file__).resolve().parents[2] / "Native network toy 2026-12-23/moves"
P = range(4)
M = dict(zip(combinations(P,2), range(4,10)))
mid = lambda i,j: M[tuple(sorted((i,j)))]
def even(g):
    return sum(g[i]>g[j] for i,j in combinations(P,2))%2==0
rot = [g for g in permutations(P) if even(g)]
I = rot[0]
F = []
for r in P:
    a,b,c = next(g[1:] for g in rot if g[0]==r)
    F.append((a,mid(r,c),b,mid(r,a),c,mid(r,b)))
S = [tuple(sorted((i,j))) for i in P for j in range(4,10) if i not in list(M)[j-4]]
def mirror(r,x):
    if x<4: return mid(r,x)
    a,b=list(M)[x-4]
    assert r in (a,b)
    return a+b-r
def label(g,x):
    if x<4: return g[x]
    i,j=list(M)[x-4]
    return mid(g[i],g[j])
def bond(a,r,b,g=I):
    assert g in rot
    return a,r,b,g[r],tuple(label(g,mirror(r,x)) for x in F[r])
def flat(L=4):
    def idx(x): return x[0]%L+L*(x[1]%L+L*(x[2]%L))
    return [bond(idx(x),p,L**3+idx(step(x,p,1))) for x in product(range(L),repeat=3) for p in P]
def step(x,p,s):
    return tuple(v+s*(p==i) for i,v in enumerate(x,1))
def pocket(start=0):
    rows=re.findall(r'B(\d) (\d{4})',(moves/'BRIEF_FOR_GPT.md').read_text(encoding='utf8'))
    assert len(rows)==20
    return [bond(start+i//4,i%4,start+5+int(b),tuple(map(int,g))) for i,(b,g) in enumerate(rows)]

class DS:
    def __init__(self):
        self.d={}
    def __call__(self,v):
        while v in self.d: v=self.d[v]
        return v
    def join(self,v,w):
        v,w=self(v),self(w)
        if v==w: return False
        self.d[v]=w
        return True

def quotient(bonds):
    vertices,edges=DS(), DS()
    graph=defaultdict(list)
    ports=set()
    for k,(a,r,b,s,ys) in enumerate(bonds,1):
        assert (a,r) not in ports and (b,s) not in ports and a!=b
        ports.update(((a,r),(b,s)))
        assert set(ys)==set(F[s])
        for i,x in enumerate(F[r]):
            vertices.join((a,x),(b,ys[i]))
            u=(a,tuple(sorted((x,F[r][i-1]))))
            v=(b,tuple(sorted((ys[i],ys[i-1]))))
            assert u[1] in S and v[1] in S
            graph[u].append((k,v))
            graph[v].append((-k,u))
            edges.join(u,v)
    return vertices,edges,graph,ports

def invert(w):
    return tuple(-x for x in reversed(w))
def reduce_word(w):
    t=[]
    for x in w:
        if t and t[-1]==-x: t.pop()
        else: t.append(x)
    while t and t[0]==-t[-1]: t=t[1:-1]
    return tuple(t)
def eliminate(gens,rels):
    # Only Tietze moves solving for a generator appearing exactly once.
    rels=[reduce_word(w) for w in rels]
    while gens:
        rels=sorted((w for w in rels if w),key=len)
        pick=next(((w,i) for w in rels for i,x in enumerate(w)
                   if w.count(x)+w.count(-x)==1),None)
        if not pick: return gens,rels
        w,i=pick
        a=w[i]; sub=w[i+1:]+w[:i]
        rep={-a:sub,a:invert(sub)}
        gens.remove(abs(a))
        rels=[reduce_word(y for x in u for y in rep.get(x,(x,))) for u in rels]
    assert not any(rels)
    return gens,rels

def analyse(bonds,sphere=False,strict=True):
    V,E,graph,ports=quotient(bonds)
    cells={a for a,_ in ports}
    assert len(ports)==4*len(cells) and len(graph)==12*len(cells)
    adj=defaultdict(set)
    tree=DS(); gens=set()
    for k,(a,r,b,s,ys) in enumerate(bonds,1):
        adj[a].add(b);adj[b].add(a)
        if not tree.join(a,b): gens.add(k)
    assert len(gens)==len(cells)+1
    color={min(cells):0}; queue=list(color)
    for a in queue:
        if strict: assert len(adj[a])==4
        for b in adj[a]:
            if b not in color: queue.append(b)
            assert color.setdefault(b,1-color[a])!=color[a]
    # Each segment has two face neighbours. Check cyclic stars and no endpoint reversal.
    ends=defaultdict(set); triangles=Counter()
    seen=set(); hist=Counter(); words=[]
    for a in cells:
        for i in range(10): triangles[V((a,i))]+=int(i<4)
    for u in graph:
        if u in seen: continue
        start=u; last=0; w=[]
        pts={V((u[0],x)) for x in u[1]}
        assert len(pts)==2
        for p in pts: ends[p].add(E(u))
        while u not in seen:
            seen.add(u)
            assert {V((u[0],x)) for x in u[1]}==pts
            assert len(graph[u])==2
            k,u=next(pair for pair in graph[u] if pair[0]!=-last)
            last=k; w.append(k)
        assert u==start
        hist[len(w)]+=1
        if sphere: words.append(tuple(x for x in w if abs(x) in gens))
    links=Counter(2*len(ends[p])-t for p,t in triangles.items()) # twice chi
    badfaces=[(a,r) for a,r in ports if len({V((a,x)) for x in F[r]})<6]
    badcells=[a for a in cells if len({V((a,x)) for x in range(10)})<10]
    if sphere:
        assert set(links)=={4},links
        g,w=eliminate(gens,words)
        assert not g,(g,w)
    return len(triangles),dict(sorted(hist.items())),dict(links),len(badfaces)//2,len(badcells)

def splice(host,i,j):
    C=len(host)//2
    a,r,b,s,H=host[i]
    addon=pocket(C)
    c,u,d,v,K=addon[j]
    for g in rot:
        if g[r]!=v: continue
        for h in rot:
            if h[u]!=s: continue
            x=bond(a,r,d,g); y=bond(c,u,b,h)
            # Composite from one bank of old disk to the other, via the cut sphere.
            match=tuple(y[4][K.index(z)] for z in x[4])==H
            yield match,host[:i]+host[i+1:]+addon[:j]+addon[j+1:]+[x,y]

def betti(bonds,p):
    # Rank of the dual 2-boundary over F_p, with signed occurrences.
    graph=quotient(bonds)[2]
    basis={};seen=set()
    for u in graph:
        if u in seen: continue
        row=Counter(); last=0
        while u not in seen:
            seen.add(u)
            last,u=next(pair for pair in graph[u] if pair[0]!=-last)
            row[abs(last)]+=1 if last>0 else -1
        v={x:z%p for x,z in row.items() if z%p}
        while v:
            i=max(v);k=v[i]
            if i not in basis:
                basis[i]={x:(z*pow(k,-1,p))%p for x,z in v.items()};break
            for x,z in basis[i].items():
                value=(v.get(x,0)-k*z)%p
                if value:v[x]=value
                else:v.pop(x,None)
    return len(bonds)//2+1-len(basis)

def test_pocket():
    orig=flat()
    print('V, edge orders, twice-chi of links, pinched faces, pinched cells')
    print('flat',analyse(orig))
    print('closed (pi1 trivial)',analyse(pocket(),sphere=True))
    out=Counter()
    for j,r in product(range(20),P):
        for yes,bonds in splice(orig,r,j):
            a=analyse(bonds)
            if yes: assert a==(142,{4:24,6:250,10:6},{4:142},0,0)
            else: assert a==(138,{4:24,6:250,30:2},{4:138},14,16)
            out[yes,str(a)]+=1
    print('20 x 4 representative openings, all twists',out)
    for ok,b in splice(orig,0,0):
        print('representative bank match',ok,'b1 mod 3',betti(b,3))
    for q in (69,74):
        ref=[bond(a,r,q+(a+k)%q) for a in range(q) for r,k in enumerate([0,1,4,16])]
        print('flat cyclic quotient',2*q, analyse(ref))
        assert analyse(ref)==(2*q,{6:4*q},{4:2*q},0,0)
    first=next(b for ok,b in splice(orig,0,0) if ok)
    for i in [next(i for i,b in enumerate(first) if b[0]==42 and b[1]==0),-1+len(first)]:
        two=next(b for ok,b in splice(first,i,0) if ok)
        print('two, second on',first[i][:4],analyse(two))
if __name__=='__main__':
    test_pocket()
