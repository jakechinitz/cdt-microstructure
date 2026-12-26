"""Verify a common primitive and quotient multiplicities for a specified reserve model."""
from same_switch import *
from beginning_audit import U,start
from face_clock_check import getdata
from geometry import mirror,label
from fractions import Fraction as Q
from math import sqrt,comb
from event_second import find
from itertools import permutations
def test_holonomy():
    count=Counter()
    # Port r of the A endpoint can be any of four. Allow all choices of old bonds.
    for r,u,H,K in product(range(4),range(4),rot,rot):
        s,v=H[r],K[u]
        for X,Y in product([g for g in rot if g[r]==v],[g for g in rot if g[u]==s]):
            h=port(H,K,X,Y)
            assert h[r]==r
            T=bond(0,r,1,H)[4];Z=bond(2,u,3,K)[4]
            a=bond(0,r,3,X)[4];b=bond(2,u,1,Y)[4]
            ok=tuple(b[Z.index(p)] for p in a)==T
            assert ok==(h==rot[0])
            if ok:
                # Change A,C,B,D frames so every map becomes identity.
                p=next(g for g in rot if g[r]==0);q=mul(p,inv(H));d=mul(p,inv(X));c=mul(d,K)
                assert mul(q,H)==mul(d,X)==p and mul(q,Y)==mul(d,K)==c
                assert all(z[i]==0 for z,i in zip((p,q,c,d),(r,s,u,v)))
            count[ok]+=1
    print('complete four-port turn table (sews and identity)',count)
def test_seeds():
    D=next(iter(L.values()))
    pre={**D,**{(a+5,r):(b+5,g) for (a,r),(b,g) in D.items()}}
    adj0=adj(pre);ends=Counter();base=adj(M[en])
    for a,b in product(D,[(i+5,j) for i,j in D]):
        for i,j in product(range(3),repeat=2):
            E=switched(pre,(*a,*b,i,j));ok=flat4(adj0,E,a,b)
            w=webD(E)
            if ok:
                assert next(aut(E,base),None)
                # Verify the 6 rim edges and 6 seam points on the first instance
                if not ends[True]:
                    assert meet(incidence(w),a,b)==(6,6)
                    print('example label pairs (A sites, before B cells and maps, after)',a,b,adj0[a],adj0[b],E[a],E[b])
            else:
                V,_,_,_=quotient(w)
                assert any(len({V((c,k)) for k in range(10)})<10 for c in range(20))
            ends[ok]+=1
    print('10+10 frame-labelled joins',ends)
    assert ends[True]==1200 and ends[False]==2400
def test_second():
    # Full relabelling group. One shared A/B choice and parity per total state.
    fac=Counter((p[0][0]<5,p[0][1] in rot) for p in aut(adj(L[start])))
    assert list(fac.values())==[60]*4
    assert autos[start]==240 and autos[en]==24
    two=240*60*2
    assert two//autos[en]==1200
    print('seed Aut by orientation',fac,'disjoint pair Aut',two,'joined',autos[en])
    # Every source x 20 prepared seed faces x 3 transported turns.
    child={c:back for c,sw,add,back in getdata()}
    totals=Counter();back_counts=Counter();samples=0
    for c,s in M.items():
        for j,m in Counter(j for k,r,j in up[c]).items():
            n=sum(y==c for z,y in child[j])
            assert m*autos[j]==3*n*autos[c]
            assert Q(20*m,60*autos[c])==Q(n,autos[j])
            assert Q(20*m*n,1)==60*Q(m*n,3)
            totals[c]+=20*m;back_counts[n]+=1;samples+=1
            if c==en:print('direct child',j,'placements',m,'actual two-web switches',20*m,'splits',n,'squared matrix element / k^2',20*m*n)
    assert set(totals.values())=={2400}
    print('20+10 joins by source count',len(totals),'per source',2400,'all',sum(totals.values()),'class pairs',samples,'reverse multiplicity',back_counts)
    print('effective h/k for prepared components 10+10, 20+10',sqrt(1200/40),sqrt(60))
    print('three identical tens -> 20+10 -> 30, first and second h/k',sqrt(3600/40),sqrt(60))
    for n in [2,3,4]:
        assert Q(comb(n,2)*1200,4*60**n*math_factorial(n))==Q(1,24*60**(n-2)*math_factorial(n-2))
from math import factorial as math_factorial
if __name__=='__main__':
    test_holonomy()
    test_second()
    test_seeds()
