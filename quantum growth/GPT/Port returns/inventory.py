"""Assign one slot per incidence of every added event, plus one axial seed per stack."""
import numpy as np
from itertools import product, combinations
from collections import Counter
from functools import lru_cache
import csv

def side(r,k,l):
    # Own rank r, own height k, opposite height l
    assert 1<=r<=k
    if k<=l: return 'remove'
    if r<=l+1: return 'add'
    return 'return'

def routing(x,E):
    # Native address at origin -> (target stack, direction, insertion gap/rank, link type).
    slots={}
    for i,k in enumerate(x):
        for r in range(1,k+1):
            slots[i,r,'in',-1]=(i,-1,r,-1)
        for r in range(1,k+2):
            slots[i,r-1,'out',-1]=(i,1,r,-1)
    for a,b in E:
        for i,j,orient in [(a,b,'out'),(b,a,'in')]:
            for r in range(1,x[i]+1):
                s=side(r,x[i],x[j])
                if s=='remove': target=(i,-1,r,j)
                elif s=='add': target=(j,1,r,i)
                else: target=None
                key=(i,r,orient,j)
                assert key not in slots
                slots[key]=target
    return slots

def main():
    # Local truth table covers all neighbours independently. No fitting to return energy.
    pair_count=0
    for k,l in product(range(33),repeat=2):
        s=routing((k,l),[(0,1)])
        t=[v for key,v in s.items() if key[-1]!=-1]
        assert len(t)==k+l
        assert t.count(None)==max(abs(k-l)-1,0)
        assert len(t)-t.count(None)==2*min(k,l)+(k!=l)
        pair_count+=1
    print('pair states',pair_count)
    E=((0,1),(1,2),(2,3),(3,0))
    @lru_cache(None)
    def routes(x):
        t=routing(x,E)
        real=[m for m in t.values() if m is not None]
        assert len(set(real))==len(real)
        return t,set(real)
    cases=flips=stubs=0
    with open('ring.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('state V slots shared return_only old_surplus'.split())
        for x in product(range(9),repeat=4):
            if sum(x)>8:continue
            cases+=1
            t,real=routes(x)
            # Independent net change in real links from vertical subdivisions and rank matching.
            def L(x):
                return sum(x)+sum(min(x[a],x[b]) for a,b in E)
            expect=set()
            for i,k in enumerate(x):
                for d in (-1,1):
                    if d==-1 and not k:continue
                    y=list(x);y[i]+=d;y=tuple(y)
                    _,back=routes(y)
                    for r in range(1,k+1+(d==1)):
                        q=[m for m in real if m[:3]==(i,d,r)]
                        assert len(q)==abs(L(y)-L(x))
                        for m in q:
                            assert (i,-d,r,m[3]) in back
                            expect.add(m);flips+=1
            assert expect==real
            idle=len(t)-len(real)
            old=sum(max(1,abs(x[a]-x[b])) for a,b in E)
            assert old-idle==len(E)
            assert len(t)==4*sum(x)+4
            w.writerow([''.join(map(str,x)),4+sum(x),len(t),len(real),idle,old])
            stubs+=idle
    print('ring states, reciprocal channels, return-only states',cases,flips,stubs)
    # central star: each pair has its own orientation, three inbound and three outbound
    E=tuple((j,0) if j<=3 else (0,j) for j in range(1,7))
    total=0
    for x in product(range(5),repeat=7):
        # Evaluate the central slot inventory at all six neighbours.
        k=x[0]
        for d in (-1,1):
            if k==0 and d<0:continue
            change=1+sum(l>=k+(d>0) for l in x[1:])
            for r in range(1,k+1+(d==1)):
                if d==1:
                    active=1+sum(l>=r and side(r,l,k)=='add' for l in x[1:])
                else:active=1+sum(side(r,k,l)=='remove' for l in x[1:])
                assert active==change
        total+=1
    print('degree-six neighbourhoods',total)
    # periodic 3-cube with directed neighbours. Check every site simultaneously.
    P=list(product(range(3),repeat=3))
    E=[(i,P.index(tuple((a+(j==axis))%3 for j,a in enumerate(p)))) for i,p in enumerate(P) for axis in range(3)]
    rng=np.random.default_rng(20261226)
    for _ in range(50):
        x=tuple(int(n) for n in rng.integers(0,8,len(P)))
        s=routing(x,E); regs=Counter((i,r,o) for i,r,o,j in s)
        for i,k in enumerate(x):
            for r in range(1,k+1):
                assert regs[i,r,'in']==regs[i,r,'out']==4
        assert len(s)==8*sum(x)+len(x)
        assert sum(a is None for a in s.values())==sum(max(0,abs(x[i]-x[j])-1) for i,j in E)
    print('50 periodic cubes verified')
if __name__=='__main__':main()
