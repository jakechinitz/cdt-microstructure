"""Exact shortest virtual-path sums for the one-bond proposal. No continuum weights.
Every intermediate open cell costs Delta. Resources and complete cells cost 0.
m changes, uniform real g, fixed marked input and output, no which-path tag.
"""
from fractions import Fraction as Q
from math import factorial,lcm
from itertools import permutations
from beginning_audit import L,web
def paths(name,ops,rm,add):
    n=len(ops);mask=(1<<n)-1
    at={}
    for i,(u,v) in enumerate(ops):
        for a in (u,v):at[a]=at.get(a,0)|(1<<i)
    # All changed incidences at each cell must agree for that cell to be closed.
    assert all(row.bit_count() in (2,4) for row in at.values())
    den=lcm(*range(1,len(at)+1));div=[None]+[den//j for j in range(1,len(at)+1)]
    rows=list(at.values())
    dp=[0]*(mask+1);dp[0]=1
    used=1;check=[0]*(n+1);check[0]=1
    for x in range(1,mask+1):
        if (x&add) and (x&rm)!=rm:continue
        if x==mask:cost=0
        else:
            cost=0
            for e in rows:
                y=e&x
                if y and y!=e:cost+=1
            assert cost
        z=x;s=0
        while z:
            r=z&-z;z-=r
            s+=dp[x-r]
        assert s>0
        dp[x]=s*div[cost] if cost else s
        used+=1;check[x.bit_count()]+=1
    c=Q(dp[mask],den**(n-1))
    count=factorial(n)//(factorial(rm.bit_count()+add.bit_count())//(factorial(rm.bit_count())*factorial(add.bit_count())))
    print(name,'moves',n,'legal prefixes as sets incl endpoints',used,'orderings',count,'short-time magnitude coefficient',Q(count,factorial(n)))
    print('positive path coefficient',c,'approx',float(c))
    if n<=5:
        b=Q(0);cnt=0
        for p in permutations(range(n)):
            x=0;u=Q(1)
            for k in p:
                x|=1<<k
                if x&add and (x&rm)!=rm:break
                if x!=mask:u/=sum(0<x&e<e for e in rows)
            else:b+=u;cnt+=1
        assert b==c and cnt==count
    return c
def run():
    t=[(a,b) for a,r,b,s,g in web(next(iter(L.values())))]
    assert len(t)==len(set(t))==20
    a,b=t[0];x,y=10,11
    s=paths('swap',[(x,y),(a,b),(x,b),(a,y)],3,12)
    assert s==Q(1,4)
    p=paths('first closed seed',t,0,0)
    # first bit opens the original host face. Two reconnections follow its removal.
    j=paths('attach ten inactive units',[(x,y),(x,b),(a,y)]+t[1:],1,6)
    print('activation / swap prefactor',float(j/s),'seed / swap prefactor',float(p/s))
    for r in [.01,.05,.1,.2]:
        print('g/Delta',r,'leading swap, seed, attach (in Delta units)',float(s)*r**4,float(p)*r**20,float(j)*r**22,'attach/swap',float(j/s)*r**18)
if __name__=='__main__':run()
