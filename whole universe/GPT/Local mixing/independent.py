from pathlib import Path
import sys,csv
sys.path.insert(0,'../Fixed time geometry')
from trade_check import read,period
from causal import check
from itertools import combinations,permutations
from fractions import Fraction as F
from collections import Counter
def verify2(stem,n=10):
    K,L,W=read(stem)
    assert len(K)==sum(1 for _ in open(stem+'.txt'))
    assert all(W[i,j]+W[j,h]==W[i,h] for s in K for i,j,h in combinations(s,3))
    T={e for e,v in L.items() if v and e[0]<e[1]}
    tag,sg=check(K,T)
    assert tag=='ok' and len({sg[e]*L[e] for e in T})==1
    assert period(W)==n
    return len(K)
def odds():
    # Every ordered pair of faces and link markers on one seven-vertex ball.
    f=(0,1,2)
    four=[f+(x,y) for x in (3,4) for y in (5,6)]
    six=[e+(3,4,y) for e in combinations(f,2) for y in (5,6)]
    u=sum(set(p[:3])==set(f) and p[3] in (3,4) for s in four for p in permutations(s))
    d=sum(set(p[:2])=={3,4} for s in six for p in permutations(s))
    assert (u,d)==(24,72)
    for m in (1,2,3):
        q=F(u,2*120*60*m);r=F(d,2*120*62)
        assert r/q==F(3*m*60,62)
        for w in (F(1,10),F(1),F(10)):
            assert q*min(1,r*w/q)==w*r*min(1,q/(r*w))
    # Exact counts for all possible block proposals on one 60-piece seed.
    K,L,_=read('ref_move2_1')
    assert len(K)==60
    picks=Counter(p[:2] for s in K for p in permutations(s))
    assert all(c==6*sum(i in s and j in s for s in K) for (i,j),c in picks.items())
    print('ordered paths',u,d,'reverse pairs and signs',2*sum(picks.values()))
if __name__=='__main__':
    odds()
    assert verify2('ref_move2_1',3)==60
    rows=[(p.stem,verify2(p.stem)) for p in sorted(Path().glob('test*_move*_1.txt'))]
    print('verified',len(rows))
    with open('probes_checked.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(('stem','pieces'));w.writerows(rows)
