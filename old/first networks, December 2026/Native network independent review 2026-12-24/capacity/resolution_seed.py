"""Unselected seed, counting completions of a partially filled capacity input.
Five colours are a gauge for the minimal completion, not five external labels.
"""

from itertools import permutations,product
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial,comb,sqrt
from fractions import Fraction as Q
import numpy as np
from scipy.linalg import expm
assert __debug__
I=tuple(range(5))
def inv(g):return tuple(g.index(i) for i in I)
def mul(g,h):return tuple(g[i] for i in h)
def parity(g):return sum(g[i]>g[j] for i in I for j in range(i+1,5))%2
def transport(r,g):
    return tuple(4 if i==r else g[i] for i in range(4))+(g[r],)
rot=[g for g in permutations(range(4)) if sum(g[i]>g[j] for i in range(4) for j in range(i+1,4))%2==0]
options=[tuple(p for p in permutations(I) if parity(p)==k) for k in range(2)]
allfaces=[(a,b,transport(r,g)) for a,b,r,g in product(range(5),range(5,10),range(4),rot)]
def seed():
    # One concrete 20-bond representative from the original beginning table.
    return [(0, 5, (4, 1, 2, 3, 0)), (0, 6, (0, 4, 2, 3, 1)), (0, 7, (0, 1, 4, 3, 2)), (0, 8, (0, 1, 2, 4, 3)), (1, 5, (4, 0, 3, 2, 1)), (1, 9, (0, 4, 2, 3, 1)), (1, 8, (0, 3, 4, 2, 1)), (1, 7, (0, 2, 3, 4, 1)), (2, 5, (4, 0, 1, 3, 2)), (2, 9, (0, 4, 1, 2, 3)), (2, 6, (0, 1, 4, 3, 2)), (2, 8, (0, 3, 1, 4, 2)), (3, 5, (4, 0, 2, 1, 3)), (3, 9, (0, 4, 3, 1, 2)), (3, 7, (0, 2, 4, 1, 3)), (3, 6, (0, 1, 2, 4, 3)), (4, 6, (4, 1, 2, 3, 0)), (4, 9, (1, 4, 3, 2, 0)), (4, 7, (1, 2, 4, 3, 0)), (4, 8, (1, 3, 2, 4, 0))]
@lru_cache(None)
def count(groups,ma=0,mb=0):
    if not groups:return int(ma==mb==31)
    n=0
    for x,y,w in groups[0]:
        if not ma&x and not mb&y:n+=w*count(groups[1:],ma|x,mb|y)
    return n
@lru_cache(None)
def assignments(fixed,side,left,right):
    if len(set(left))<len(left) or len(set(right))<len(right):return ()
    c=Counter()
    for p in ([I] if fixed else options[side]):
        x=sum(1<<p[j] for j in left);y=sum(1<<p[j] for j in right)
        c[x,y]+=1
    return tuple((x,y,w) for (x,y),w in sorted(c.items()))
def completions(S):
    # transport maps the port frame in the source to the target
    G=defaultdict(list)
    for a,b,T in S:
        G[a].append((b,inv(T)));G[b].append((a,T))
    groups=[];seen={}
    for root in range(10):
        if root in seen:continue
        todo=[root];seen[root]=I
        for v in todo:
            for u,t in G[v]:
                p=mul(seen[v],t)
                if u not in seen:seen[u]=p;todo.append(u)
                elif p!=seen[u]:return 0
        left=tuple(sorted(seen[v][4] for v in todo if v<5))
        right=tuple(sorted(seen[v][4] for v in todo if v>=5))
        c=assignments(root==0,int(root>=5),left,right)
        if not c:return 0
        groups.append(c)
    return count(tuple(sorted(groups,key=lambda c:(len(c),c))))
def outgoing(S):
    busy={(a,T.index(4)) for a,b,T in S}|{(b,T[4]) for a,b,T in S}
    pairs={(a,b) for a,b,T in S}
    z={}
    for e in allfaces:
        a,b,T=e
        if (a,b) in pairs or (a,T.index(4)) in busy or (b,T[4]) in busy:continue
        n=completions(S+[e])
        if n:z[e]=n
    d=completions(S)
    assert sum(z.values())==(20-len(S))*d
    return z
