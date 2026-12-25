"""Exact finite checks for IS_ONE_EVENT_FOUR_BONDS.md. Run python -B indivisible.py."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product, combinations
from math import factorial, comb
from renew import flat, insert, color
from geometry import pocket
from transition import automorphisms, G as port_map, inv, compose
from geometry import rot

assert __debug__

def witness():
    # Matrix units |i><j| on untouched modes survive, including coherences.
    # Phi projector in basis (reference,untouched). Compare to independent I/d x I/d.
    for k in (1,2,4):
        d=2**(4-k)
        entries={(i*d+i,j*d+j):Fraction(1,d) for i,j in product(range(d),repeat=2)}
        passed=sum(v*entries[j,i] for (i,j),v in entries.items())
        reset=sum(v/d**2 for (i,j),v in entries.items() if i==j)
        assert passed==1 and reset==Fraction(1,d**2)
        print("local halves replaced",k,"untouched matrix units",d*d,
              "reference test pass",str(passed),"full reset pass",str(reset),
              "gap",str(passed-reset))

def order(seq):
    return -1 if sum(x>y for x,y in combinations(seq,2))%2 else 1

def apply_cycles(occupied,blocks):
    # Old, fresh, blank history, in that order. Re-sort fermions after EACH block.
    sign=1
    for block in blocks:
        routed=[(x-8)%24 if x%8 in block else x for x in occupied]
        sign*=order(routed)
        occupied=sorted(routed)
    return sign,occupied

def coherent_star():
    # 4 modes at the center, one at each of its four neighbors.
    # Two full-bond groups, four single bonds, or five site groups.
    partitions=[[(0,1,4,5),(2,3,6,7)],[(i,i+4) for i in range(4)],
                [(0,1,2,3),(4,),(5,),(6,),(7,)]]
    count=0
    for bits in product(range(2),repeat=8):
        old=[i for i,b in enumerate(bits) if b]
        for ends in product(range(2),repeat=4):
            # Fresh amplitude = order(term)/4. Compare signed numerators.
            term=[i+4*b for i,b in enumerate(ends)]
            inp=old+[8+i for i in sorted(term)]
            target=sorted(term)+[16+i for i in old]
            for blocks in partitions:
                s,out=apply_cycles(inp,blocks)
                assert out==target and s*order(term)==order(term)
            count+=1
    print("4-edge mode check",count,"signed basis terms per partition,",len(partitions),"partitions")

def audit(web):
    A,B,c=color(web)
    nbr=defaultdict(set)
    four=defaultdict(set)
    two=defaultdict(set)
    for (a,b),k in c.items():
        nbr[a].add(b)
        nbr[b].add(a)
        for x in (a,b):
            four[x].add(a)
            two[x].add(a if k<2 else b)
        if k==0:
            four[b].add(a) # matched residual
            four[a].add(a)
    for x in A|B:
        two[x].add(x) # own residual
        assert len(nbr[x])==4
    # Propagate either possible initial host value over every edge.
    root=min(A)
    for seed in (0,1):
        owner={root:seed}
        stack=[root]
        while stack:
            u=stack.pop()
            for v in nbr[u]:
                if v not in owner:
                    owner[v]=1-owner[u]
                    stack.append(v)
                assert owner[u]+owner[v]==1
        assert owner.keys()==A|B
        assert {v for v in owner if owner[v]}==(A if seed else B)
    n=len(A|B)
    h4,h2=[Counter(map(len,g.values())) for g in (four,two)]
    assert h4=={1:n//2,4:n//2} and h2=={3:n}
    return n,dict(sorted(h4.items())),dict(h2)

def symmetry():
    # Edge orientation points to its owner. S stores just the A-owned edges.
    A,B,f=color(pocket())
    edge=set(f)
    maps=[q for q,_ in automorphisms()]
    assert len(maps)==60
    def all_regular(k):
        rows=[list(combinations(sorted(e for e in edge if e[0]==a),k)) for a in sorted(A)]
        for pick in product(*rows):
            s=frozenset(e for row in pick for e in row)
            if all(sum(y==b for x,y in s)==k for b in B):
                yield s
    def act(s,q):
        return frozenset((q[a],q[b]) for a,b in s)
    def orbits(pool):
        sizes=Counter()
        unseen=pool.copy()
        while unseen:
            s=next(iter(unseen))
            orb={act(s,q) for q in maps}
            assert orb<=unseen
            sizes[len(orb)]+=1
            unseen-=orb
        return dict(sorted(sizes.items()))
    seam=[q for q in maps if q[0]==0 and q[5]==5]
    assert len(seam)==3
    assert len({(q[0],q[5]) for q in maps})==20
    for name,pool in [('four hosts',{frozenset(),frozenset(edge)}),
                      ('two hosts',set(all_regular(2))),
                      ('residual matchings',set(all_regular(1)))]:
        size=orbits(pool)
        fixed=sum(all(act(s,q)==s for q in seam) for s in pool)
        assert (len(pool),size.get(1,0),fixed)=={
            'four hosts':(2,2,2),'two hosts':(216,0,0),'residual matchings':(44,0,2)
        }[name]
        print(name,"total",len(pool),"orbit sizes: multiplicities",size,"fixed with cut marked",fixed)
    pairs=set(all_regular(2))
    assert all(sum(e in s for s in pairs)*2==len(pairs) for e in edge)
    # Compare a correlated schedule against separate neighbor measurements.
    edges=sorted(e for e in edge if e[0]==0)
    choices=Counter(tuple(int(e not in s) for e in edges) for s in pairs)
    assert len(choices)==6 and set(choices.values())=={36}
    independent=Counter(sum(z) for z in product((0,1),repeat=4))
    wrong=Fraction(16-independent[2],16)
    misses=Fraction(sum(abs(k-2)*v for k,v in independent.items()),16)
    assert wrong==Fraction(5,8) and misses==Fraction(3,4)
    print("symmetric separate neighbors: minimum failure probability",wrong,
          "minimum mean disputed edges",misses,"correlated schedules per local pair",36)
    # Pairings without ownership (no order between the pairs).
    for group in (maps,seam):
        for sub in ([q for q in group if q[0]==0],):
            adj={b for a,b in edge if a==0}
            partitions={frozenset((frozenset(z),frozenset(adj-set(z)))) for z in combinations(adj,2)}
            assert len(partitions)==3
            assert not any(all(frozenset(frozenset(q[b] for b in p) for p in z)==z
                               for q in sub) for z in partitions)

def rotations_at(web,root):
    # Determine each candidate automorphism by fixing one cell and its frame.
    # On a directed face of transport t, t' h_source = h_destination t.
    arcs={}
    for e in web:
        a,r,b,s,_=e
        t=port_map(e)
        arcs[a,r]=b,t
        arcs[b,s]=a,inv(t)
    def extend(h):
        known={root:(root,h)}
        stack=[root]
        while stack:
            u=stack.pop()
            image,frame=known[u]
            for i in range(4):
                v,t=arcs[u,i]
                dest,t2=arcs[image,frame[i]]
                value=dest,compose(t2,compose(frame,inv(t)))
                if v in known and known[v]!=value:
                    return False
                if v not in known:
                    known[v]=value
                    stack.append(v)
        assert len(known)==len(set(v for v,g in known.values()))==len(web)//2
        return True
    group=[h for h in rot if extend(h)]
    invariant=[p for p in combinations(range(4),2)
               if all({h[i] for i in p}==set(p) for h in group)]
    return len(group),len(invariant)

def graphs():
    w0=flat()
    w1=insert(w0,w0[0])
    print("cells, histogram of contributing groups per cell (four, two)")
    for name,w in [('closed',pocket()),('flat',w0),('one',w1),('nested',insert(w1,w1[-1]))]:
        r=rotations_at(w,0)
        assert r==((12,0) if name in ('closed','flat') else (3,0))
        print(name,*audit(w),"root rotations, fixed pairs",r)
    for edge in w1:
        assert audit(insert(w1,edge))[0]==148
    print("second attachment sites checked",len(w1))
    n=len(w0)//2
    print("flat: fixed bins, conditioned independent Poisson",
          format(2*factorial(n//2)/n**(n//2),'.7g'),
          "uniform distinct bins",format(2/comb(n,n//2),'.7g'))

if __name__=='__main__':
    witness()
    coherent_star()
    symmetry()
    graphs()
