"""Verify the local forcing argument without a cutoff on the future layer size."""
from itertools import permutations,product,combinations
from collections import Counter,defaultdict
from math import factorial
import json
from pathlib import Path
from datetime import datetime

def require(x):
    if not x:raise ValueError('counterexample')
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
directions=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
O=(0,0,0,0)
D=range(4)
def valid(n):
    # Remove words without a second completion of every internal one-rank hole.
    words=set(product(D,repeat=n))
    sizes=[len(words)]
    while True:
        alive=set(words)
        for i in range(n-1):
            bins=Counter((w[:i],add(directions[w[i]],directions[w[i+1]]),w[i+2:]) for w in words)
            alive={w for w in alive if bins[w[:i],add(directions[w[i]],directions[w[i+1]]),w[i+2:]]>=2}
        if words==alive:break
        words=alive;sizes.append(len(words))
    require(words==set(permutations(D,n)))
    return words,sizes

def force():
    triples,s3=valid(3)
    quartets,s4=valid(4)
    groups=defaultdict(set)
    for w in triples:
        earlier=[x for x in D if (x,)+w in quartets]
        require(len(earlier)==1)
        y=earlier[0]
        seen=set([O])
        for i in w:
            # By exchanging adjacent steps of the three-step prefix the last
            # rank before O may be any -e_i. Enumerate all second completions.
            p=tuple(-j for j in directions[i])
            order=tuple(v for v in w if v!=i)
            choices={add(p,directions[j]) for j in D if j!=i and order+(j,) in triples}
            require(len(choices)==1)
            seen.update(choices)
        wanted={sub(directions[y],v) for v in directions}
        require(seen==wanted and len(seen)==4)
        groups[y].add(tuple(sorted(seen)))
    require(len(groups)==4 and all(len(x)==1 for x in groups.values()))
    # Test possible sharing of the same successor for any two different labels.
    sets=[set(next(iter(groups[y]))) for y in D]
    union=[len(a|b) for a,b in combinations(sets,2)]
    require(union==[7]*6)
    # Check recentering from every other predecessor.
    for d in D:
        for b in D:
            offset=sub(directions[d],directions[b])
            require({add(offset,u) for u in sets[b]}==sets[d])
    # Alternate enumeration of the possible in-neighborhoods. Each of the
    # three preceding sites needs another successor besides O in this set.
    neighbors=set.union(*sets)-{O}
    require(len(neighbors)==12)
    survivors=[]
    for d in D:
        opts=0
        for triplet in combinations(sorted(neighbors),3):
            for i in D:
                if i==d:continue
                p=tuple(-x for x in directions[i])
                new=[u for u in triplet if sub(u,p) in directions]
                before=[a for a in D if a!=i and a!=d]
                if not any(tuple(before)+(directions.index(sub(u,p)),) in triples for u in new):break
            else:
                opts+=1
                require(set(triplet)|{O}==sets[d])
        survivors.append(opts)
    require(survivors==[1]*4)
    return dict(triple_peel=s3,quartet_peel=s4,permutations=len(triples),required_parents=[sorted(x) for x in sets],
                sizes_if_shared=union,alternatives_tested_per_label=220,incoming_sets_per_label=survivors)

if __name__=='__main__':
    r=force()
    print(r)
    with open('rigidity_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.json','x') as f:json.dump(r,f,indent=2)
