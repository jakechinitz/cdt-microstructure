"""Exact five-color, 32-facet search, seeded at the standard regular flag."""
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
from math import factorial
import json
V=range(5)
F=frozenset
full=F(range(32))
base=tuple(tuple(int(j<i) for j in range(4)) for i in V)
def delta(v,w):return tuple(y-x for x,y in zip(v,w))
def plus(v,w):return tuple(x+y for x,y in zip(v,w))
def tick(v):return sum(v)
def regular(s):
    t=sorted(s,key=tick)
    return all(d in (0,1) for x,y in zip(t,t[1:]) for d in delta(x,y)) and all(d in (0,1) for d in delta(t[0],t[-1]))
def other(s,i):
    k=sorted(V,key=lambda a:tick(s[a]))
    p=k.index(i)
    if p==0:return plus(s[k[4]],delta(s[k[0]],s[k[1]]))
    if p==4:return plus(s[k[0]],delta(s[k[4]],s[k[3]]))
    return plus(s[k[p-1]],delta(s[i],s[k[p+1]]))
def vertex(alt,i,bit):return alt[i] if bit else base[i]
def face(alt,m):return tuple(vertex(alt,i,m>>i&1) for i in V)
def inside(alt):
    return F(m for m in full if None not in (s:=face(alt,m)) and regular(s))
def search():
    # A new old-side vertex must be reached by a facet adjacency.
    states={(None,)*5};todo=list(states)
    while todo:
        a=todo.pop()
        for m in inside(a):
            s=face(a,m)
            for i in V:
                if a[i] is not None:continue
                b=a[:i]+(other(s,i),)+a[i+1:]
                if b not in states:
                    states.add(b);todo.append(b)
    return states

@lru_cache(None)
def shell(C):
    import random
    rng=random.Random(123)
    for trial in range(10):
        left=set(C)
        path=[]
        while len(left)>1:
            opts=[]
            for m in left:
                adj=sum(1<<i for i in V if (m^(1<<i)) in left)
                if adj and adj!=31 and all((m^u)&adj for u in left if u!=m):
                    opts.append(m)
            if not opts:break
            if not trial:
                m=min(opts,key=lambda a:(sum((a^(1<<i)) in left for i in V),a))
            else:
                m=rng.choice(sorted(opts))
            left.remove(m)
            path.append(m)
        if len(left)==1:return tuple(left)+tuple(reversed(path))
    return ()

def support(C):
    return F((i,m>>i&1) for m in C for i in V)
def edges(C):
    return F(((i,m>>i&1),(j,m>>j&1)) for m in C for i,j in combinations(V,2))
def code(m):
    return ''.join(str(m>>i&1) for i in V)
def complete(alt):
    # Other-side vertices absent before the move can be assigned base tick
    # or a congruent extreme if it gives two adjacent windows.
    for t in product(*[([sum(a)] if a else [i-5,i,i+5]) for i,a in enumerate(alt)]):
        times=tuple((i,t[i]) for i in V)
        if all(abs(times[i][p]-times[j][q])<=4 for i,j in combinations(V,2) for p,q in product((0,1),repeat=2)):
            yield times
def key(x):return tuple(sorted(x))
def degree_data(A,B,times):
    def short(e):
        u,v=e
        return abs(times[u[0]][u[1]]-times[v[0]][v[1]])==1
    count={u:([4,4] if u in support(A) else [0,0]) for u in support(full)}
    def update(e,sign):
        if short(e):
            a,b=sorted(e,key=lambda u:times[u[0]][u[1]])
            count[a][1]+=sign;count[b][0]+=sign
    for e in edges(B)-edges(A):update(e,1)
    for e in edges(A)-edges(B):update(e,-1)
    return count
def valid_pair(A,B,alt):
    # An old face without a boundary occurrence cannot also occur outside.
    for size in range(1,5):
        for subset in combinations(V,size):
            mask=sum(1<<i for i in subset)
            for bits in {m&mask for m in A}:
                if any(m&mask==bits for m in B):continue
                s=sorted([sum(face(alt,bits)[i]) for i in subset])
                gaps=[v-u for u,v in zip(s,s[1:])]+[5+s[0]-s[-1]]
                d=1
                for g in gaps:d*=factorial(g)
                if d!=2**(5-size):return False
    # For the induced complex every old-simplex face on these named vertices
    # occurs on side A. Require that property even for lower-dimensional cliques.
    for size in range(1,5):
        for subset in combinations(V,size):
            mask=sum(1<<i for i in subset)
            for bits in {m&mask for m in B}-{m&mask for m in A}:
                v=[face(alt,bits)[i] for i in subset]
                if None not in v and regular(v):return False
    return True
def scan():
    states=search();rows=[];counts=Counter()
    for alt in sorted(states,key=str):
        A=inside(alt);B=full-A
        for times in complete(alt):
            counts['span']+=1
            if not valid_pair(A,B,alt):continue
            counts['exterior']+=1
            if not (shell(A) and shell(B)):continue
            counts['balls']+=1
            degrees=degree_data(A,B,times)
            fresh=support(B)-support(A)
            both=all(min(degrees[u])>=1 for u in fresh)
            if both:counts['both']+=1
            exact=all(p==[4,4] for p in degrees.values())
            if exact:counts['exact']+=1
            rows.append(dict(size=len(A),new=32-len(A),masks=[code(m) for m in sorted(A)],
                alt=alt,times=times,fresh=len(fresh),new_in_out=sorted(degrees[u] for u in fresh),
                changed_degrees=sorted(p for u,p in degrees.items() if p!=[4,4]),
                both=both,exact=exact,shellA=list(shell(A)),shellB=list(shell(B))))
    return states,counts,rows
if __name__=='__main__':
    states,counts,rows=scan()
    print(len(states),counts)
    print('before, new vertices, no source or sink',Counter((r['size'],r['fresh'],r['both']) for r in rows))
    for size in sorted(set(r['size'] for r in rows)):
        r=min([x for x in rows if x['size']==size],key=lambda r:(not r['both'],r['fresh'],len(r['changed_degrees'])))
        print(size,r['masks'],r['times'],r['new_in_out'],r['changed_degrees'])
