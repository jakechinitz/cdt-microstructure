"""Exhaust strict embedded-cell candidates for 8,10,12,14 cages.
Indices here are neighbours, not local port numbers. No assumption of shellability.
"""
from geometry import *


def partitions(n,low=2):
    if n==0: yield []
    for k in range(low,n+1):
        for p in partitions(n-k,k): yield [k]+p

def graphs(n):
    # Connectedness tested below. The excluded edges at n=6 form even cycles.
    if n<=5:
        yield str(n),[tuple(j for j in range(n) if i!=j or n==4) for i in range(n)]
    elif n==6:
        for p in partitions(n):
            nxt=[]
            for k in p:
                j=len(nxt)
                nxt.extend(j+(i+1)%k for i in range(k))
            yield str(p),[tuple(j for j in range(n) if j not in (i,nxt[i])) for i in range(n)]
    elif n==7:
        # Unordered rows of the cubic complement. Fix one row to 012.
        triples=list(combinations(range(7),3))
        def build(rows,j,counts):
            if len(rows)==7:
                yield tuple(rows)
                return
            for i in range(j,len(triples)):
                t=triples[i]
                c=[x+(k in t) for k,x in enumerate(counts)]
                if max(c)<=3 and min(c)+6-len(rows)>=3:
                    yield from build(rows+[t],i,c)
        seen=set()
        for rows in build([triples[0]],0,[1,1,1,0,0,0,0]):
            if rows in seen:continue
            for t in set(rows):
                for u in permutations(t):
                    for v in permutations(set(range(7))-set(t)):
                        g=u+v
                        seen.add(tuple(sorted(tuple(sorted(g.index(x) for x in r)) for r in rows)))
            yield '.'.join(''.join(map(str,r)) for r in rows),[tuple(j for j in range(n) if j not in r) for r in rows]
    else: raise ValueError(n)

def possible(A,B):
    # Select the T corners around one point. A chosen T touches three B cells.
    # Each touched B must host exactly two such corners via a single M.
    n=len(A)
    bits={x:1<<i for i,x in enumerate(
        [('t',a,b) for a in range(n) for b in A[a]]+
        [('m',b,a,c) for b in range(n) for a,c in combinations(B[b],2)])}
    candidates={}
    for size in [2,4]:
        if 3*size>2*n: continue
        for cells in combinations(range(n),size):
            for omit in product(*(A[a] for a in cells)):
                d=defaultdict(list); mask=0
                for a,r in zip(cells,omit):
                    mask |= bits['t',a,r]
                    for b in A[a]:
                        if b!=r: d[b].append(a)
                if any(len(z)!=2 for z in d.values()):continue
                tree=DS(); entries=[]
                for b,(a,c) in d.items():
                    tree.join(a,c)
                    mask |= bits['m',b,a,c]
                    entries.extend([(a,b,omit[cells.index(a)],c),(c,b,omit[cells.index(c)],a)])
                if len({tree(a) for a in cells})==1: candidates[mask]=entries
    return candidates

def cover(candidates,n):
    options=[[] for j in range(10*n)]
    for key in candidates:
        for j in range(10*n):
            if key>>j&1: options[j].append(key)
    def go(todo,chosen):
        if not todo:
            yield chosen
            return
        q=todo; best=None
        while q:
            bit=q&-q; q-=bit
            o=[x for x in options[bit.bit_length()-1] if x&todo==x]
            if not o:return
            if best is None or len(o)<len(best):best=o
        for x in best: yield from go(todo^x,chosen+[x])
    yield from go((1<<(10*n))-1,[])

def check(A,B,items):
    # A corner assignment fixes the opposite map on each hexagon.
    n=len(A); perm={(a,b):{b:a} for a in range(n) for b in A[a]}
    for a,b,r,c in items:perm[a,b][r]=c
    signs={0:False}; todo=[0]; raw={}
    for (a,b),g in perm.items():
        h=tuple(B[b].index(g[r]) for r in A[a])
        assert sorted(h)==list(P)
        raw[a,b]=h
    for x in todo:
        for y in (A[x] if x<n else B[x-n]):
            a,b=(x,y) if x<n else (y,x-n)
            z=b+n if x<n else a
            parity=signs[x]^ (not even(raw[a,b]))
            if z not in signs: todo.append(z)
            if signs.setdefault(z,parity)!=parity:return 'parity'
    if len(todo)!=2*n:return 'disconnected'
    def frame(x):return (1,0,2,3) if signs[x] else I
    bonds=[]
    for (a,b),g in raw.items():
        h=tuple(frame(b+n)[g[i]] for i in frame(a))
        bonds.append(bond(a,frame(a)[A[a].index(b)],n+b,h))
    v,h,l,p,c=analyse(bonds)
    if c:return 'repeated'
    if set(l)!={4}:return 'links'
    V,E,graph,ports=quotient(bonds)
    tr=DS(); gens=set()
    for k,(a,_,b,_,_) in enumerate(bonds,1):
        if not tr.join(a,b): gens.add(k)
    rows=[]; seen=set()
    for u in graph:
        if u in seen: continue
        row=[]; last=0
        while u not in seen:
            seen.add(u)
            last,u=next(p for p in graph[u] if p[0]!=-last)
            if abs(last) in gens: row.append(last)
        rows.append(tuple(row))
    basis={}
    for r in rows:
        z=0
        for i in r:z^=1<<abs(i)
        while z:
            j=z.bit_length()
            if j not in basis: basis[j]=z;break
            z^=basis[j]
    b1=len(gens)-len(basis)
    if b1==0:
        assert not eliminate(gens,rows)[0]
    return ('sphere' if b1==0 else 'b1 mod 2 = '+str(b1),tuple(h.items()))
if __name__=='__main__':
    for n in [4,5,6,7]:
        for name,A in graphs(n):
            B=[tuple(a for a in range(n) if b in A[a]) for b in range(n)]
            C=possible(A,B)
            R=Counter(check(A,B,[v for k in sol for v in C[k]]) for sol in cover(C,n))
            print(2*n,name,'local choices',len(C),'covers',sum(R.values()),R,flush=True)
