"""Finite necessary neighbourhood checks for k added history bits. No constraints on unknown external neighbours."""
import numpy as np
from itertools import product
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
import csv
def build(k,R=2,d=4,geo=False,edge=False):
    pos=[p for p in product(range(-R,R+1),repeat=d) if sum(map(abs,p))<=R]
    sites={p:i for i,p in enumerate(pos)}
    def plus(p,j,s):return (*p[:j],p[j]+s,*p[j+1:])
    o=(0,)*d;B=1<<k
    x=lambda p,b:sites[p]*B+b
    n=len(pos)*B
    rows=[];lower=[];upper=[]
    def con(terms,lo,hi=np.inf):
        rows.append(terms);lower.append(lo);upper.append(hi)
    for p in pos:
        con([(x(p,b),1) for b in range(B)],1)
        interior=sum(map(abs,p))<R
        for b in range(B):
            for s in [-1,1]:
                adj=[plus(p,j,s) for j in range(d)]
                bit=[b^(1<<i) for i in range(k) if bool(b&(1<<i))==(s<0)]
                if interior:
                    terms=[(x(q,b),1) for q in adj]+[(x(p,c),1) for c in bit]
                    con(terms+[(x(p,b),-d)],0)
                    if bit:con(terms+[(x(p,b),len(bit))],0,d+len(bit))
                for q in adj:
                    if q not in sites:continue
                    # if a b-labelled event has no new-bit step in this direction, every original direction must be present
                    con([(x(q,b),1),(x(p,b),-1)]+[(x(p,c),1) for c in bit],0)
                    if edge and b==0 and s==1:
                        for subset in range(1<<B):
                            con([(x(p if subset&(1<<a) else q,a),1) for a in range(B)],1)
            if geo:
                for q in pos:
                    ds=[(j,1 if q[j]>p[j] else -1) for j in range(d) if q[j]!=p[j]]
                    near=[plus(p,j,s) for j,s in ds]
                    if any(u not in sites for u in near):continue
                    for c in range(B):
                        if b==c and len(ds)<=1:continue
                        move=[b^(1<<j) for j in range(k) if (c^b)&(1<<j)]
                        if p==q and len(move)<=1:continue
                        con([(x(p,b),-1),(x(q,c),-1)]+[(x(r,b),1) for r in near]+[(x(p,e),1) for e in move],-1)
    def solve(sets,bad=None,extra=None):
        nr=len(rows);lo=np.zeros(n);hi=np.ones(n)
        for p,S in sets.items():
            for b in range(B):lo[x(p,b)]=hi[x(p,b)]=int(b in S)
        if bad:
            for expected in bad:
                con([(x(p,b),-1 if b in S else 1) for p,S in expected.items() for b in range(B)],1-sum(map(len,expected.values())))
        if extra:
            for terms,low,high in extra:
                con([(x(p,b),c) for p,b,c in terms],low,high)
        ind=[(i,j,a) for i,v in enumerate(rows) for j,a in v];r,c,a=zip(*ind)
        M=coo_matrix((a,(r,c)),shape=(len(rows),n)).tocsc()
        ans=milp(np.zeros(n),integrality=np.ones(n),bounds=Bounds(lo,hi),constraints=LinearConstraint(M,lower,upper),options={'time_limit':25.})
        del rows[nr:];del lower[nr:];del upper[nr:]
        assert ans.status in (0,2),ans.message
        if ans.status==2:return None
        assert abs(ans.x-ans.x.round()).max()<1e-6
        return {p:tuple(b for b in range(B) if ans.x[x(p,b)]>.5) for p in pos}
    return solve,o,lambda j,s:plus(o,j,s)
def one():
    solve,o,e=build(1)
    expected=[]
    for j in range(4):
        expected.append({e(i,s):((int(s>0),) if i==j else (0,1)) for i in range(4) for s in [-1,1]})
    for a in expected:assert solve({o:(0,1),**a}) is not None
    return solve({o:(0,1)},expected)
def test(geo,edge):
    solve,o,e=build(2,geo=geo,edge=edge)
    full=(0,1,2,3)
    # At full central square, 00 must lose two successors. Relabel original axes to 0,1.
    expected=[]
    for j in [0,1]:
        expected.append({e(i,s):tuple(b for b in full if i>=2 or ((b>>(j^i))&1)==int(s>0)) for i in range(4) for s in [-1,1]})
    for a in expected:assert solve({o:full,**a}) is not None
    ans=solve({o:full},expected+[{e(j,1):tuple([0]+[b for b in range(1,4) if (bits>>(b-1))&1])} for j in [0,1] for bits in range(8)])
    def show(name,out):
        print(geo,edge,name,'impossible' if out is None else [out[e(i,s)] for s in [-1,1] for i in range(4)],flush=True)
    show('nonproduct full',ans)
    show('fork',solve({o:(0,1,2)}))
    show('chain',solve({o:(0,1,3)}))
if __name__=='__main__':
    print('one nonplanar',one(),flush=True)
    for mode in [(False,False),(True,True)]:test(*mode)
