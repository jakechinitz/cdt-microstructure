"""Unselected seed, counting completions of a partially filled capacity input.
Five colours are a gauge for the minimal completion, not five external labels.
"""
from beginning_audit import L,web,rot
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
options=[tuple(p for p in permutations(I) if parity(p)==k) for k in range(2)]
allfaces=[(a,b,transport(r,g)) for a,b,r,g in product(range(5),range(5,10),range(4),rot)]
def seed():
    return [(a,5+b,transport(r,rot[k])) for (a,r),(b,k) in next(iter(L.values())).items()]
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
def inspect():
    full=seed()
    assert len(set(allfaces))==1200 and all(parity(e[2])==1 for e in allfaces)
    D=completions([])
    assert D==factorial(4)*factorial(5)*12**9
    assert completions(full)==1
    assert all(completions(full[:j]+full[j+1:])==1 for j in range(20))
    total=factorial(5)*24**10*3**20
    print('seed complete, D, full simple port and turn assignments, conditional fraction',D,total,Q(D,total),D/total)
    print('symmetry reduced',D//(120*12**5))
    S=[]
    for i in range(21):
        z=outgoing(S);d=completions(S)
        print('k',i,'completions',d,'available',len(z),'d(child)/d(parent) histogram',dict(Counter(str(Q(n,d)) for n in z.values())))
        if i<20:
            assert full[i] in z
            S.append(full[i])
    for j in range(4):
        S=[];rng=np.random.default_rng(719+j);prop=Q(1)
        for k in range(20):
            z=outgoing(S)
            p=list(z)[int(rng.integers(len(z)))]
            prop*=Q(z[p],completions(S))
            S.append(p)
        assert prop==Q(1,D) and completions(S)==1
    print('prefix checks: all 21 levels + 4 additional orderings, product of squared weights',prop)
    H=np.zeros((21,21))
    for k in range(20):H[k,k+1]=H[k+1,k]=sqrt((k+1)*(20-k))
    for t in [0.11,np.pi/4,np.pi/2]:
        U=expm(-1j*t*H);p=U[:,0]
        expected=[sqrt(comb(20,k))*(-1j*np.sin(t))**k*np.cos(t)**(20-k) for k in range(21)]
        assert np.allclose(p,expected)
        print('gt',t,'complete weight',abs(p[-1])**2,'partial',sum(abs(p[1:-1])**2),'reverse error',np.linalg.norm(U.conj().T@U-np.eye(21)))
if __name__=='__main__':inspect()
