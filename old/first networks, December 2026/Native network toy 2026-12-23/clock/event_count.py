# If every bond is renewed once per tick and every event renews all four bonds of some cell, how many events are there, and which cells host them?
# Exhaustive: exact covers of all bonds by four-bond stars. Star centres must touch every bond exactly once.
import sys,random
sys.path.insert(0,'/tmp/net');sys.path.insert(0,'/tmp/mv')
from topo import PERM
def flat(L): return {(a,j):((a%L+(j==1))%L+L*((a//L%L+(j==2))%L+L*((a//L//L+(j==3))%L))) for a in range(L**3) for j in range(4)}
def solve(bonds,n):   # centre(x)=1 iff cell x hosts an event; each bond needs exactly one centre
    nb={}
    for (a,p),b in bonds.items(): nb.setdefault(a,[]).append(n+b);nb.setdefault(n+b,[]).append(a)
    sols=[]
    for s0 in (0,1):
        c={0:s0};q=[0];ok=True
        for x in q:
            for y in nb[x]:
                if y in c: ok&=c[y]!=c[x]
                else: c[y]=1-c[x];q.append(y)
        if ok and len(c)==2*n: sols.append(c)
    return sols
for L in (3,4,5):
    n=L**3;S=solve(flat(L),n)
    print("flat",2*n,"cells: solutions",len(S),"events",[sum(c.values()) for c in S],"hosts all one kind",[len({x>=n for x in c if c[x]})==1 for c in S])
random.seed(5)
from itertools import combinations
eta=0.0298668443935
from math import exp
S={s:48-((sum(s))**2-sum(m*m for m in s))/3 for s in combinations(range(-3,4),4)};keys=list(S);w=[exp(-eta*S[k]) for k in keys];N=400000;bad=0
for _ in range(N):
    x=[random.choice(k) for k in random.choices(keys,w,k=4)];bad+=len(set(x))<4
print("owner labels give a neighbour a repeated letter: %.3f"%(bad/N))
print("shared-letter space per cell",7**2*2,"needed by Q.11",105)
print("adjacent bond pairs in one event: four-bond",3/6,"two-bond",round(1/6,3))
