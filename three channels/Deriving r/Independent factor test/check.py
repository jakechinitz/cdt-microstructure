"""Run the independent tests. Writes nothing unless redirected."""
from paired import compare
import math,itertools as it
from collections import Counter
import numpy as np
import ranks,slabs,json
def growth(r):
    # S^3 x I using the boundary of a simplex. Subdivide just one upper spatial tetrahedron.
    S=set(it.combinations(range(5),4));slab=set()
    for tet in S:
        for i in range(4):slab.add(tuple([(0,v) for v in tet[:i+1]]+[(1,v) for v in tet[i:]]))
    top=min(S)
    old=((0,top[0]),)+tuple((1,v) for v in top)
    slab.remove(old)
    for f in it.combinations(top,3):
        slab.add((old[0],)+tuple((1,v) for v in f)+( (1,5), ))
    W=Counter(w for c in slab for w in it.combinations(c,4))
    assert set(W.values())=={1,2}
    upper=(S-{top})|{f+(5,) for f in it.combinations(top,3)}
    assert {w for w,m in W.items() if m==1}=={tuple((t,v) for v in tet) for t,Q in [(0,S),(1,upper)] for tet in Q}
    q=Counter(sum(t for t,i in c) for c in slab)
    assert q=={1:5,2:5,3:5,4:8}
    vol=sum(slabs.geom(k,r)[0]*c for k,c in q.items())
    return dict(r=r,start=len(S),finish=len(upper),N41=q[1]+q[4],N32=q[2]+q[3],volume=vol)
def split():
    # Coefficients squared, so each maximal projection has rational entries after squaring.
    for n in it.product(range(7),repeat=5):
        direct=math.prod(math.comb(6,i) for i in n)
        middle=math.comb(18,sum(n[:3]))
        a=math.prod(math.comb(6,i) for i in n[:3])
        b=middle*math.comb(6,n[3])*math.comb(6,n[4])
        assert direct*middle==a*b
    return 7**5
def main():
    stars=ranks.test()
    for t,dm,dn in [(3,7,7),(4,19,31)]:
        s=stars[str(t)]
        assert (s['old'],s['larger'],s['larger_fixed'],s['stacked'])==(dm,dn,dn,dm+dn)
        assert s['larger_cycle_paired']['rank']==dn
    assert stars['3']['own_face']==0 and stars['4']['paper_cycle_paired']['rank']==19
    paired={str(t):[compare(t,j) for j in [13,18371]] for t in (3,4)}
    for t,dm,dn in [(3,7,7),(4,19,31)]:
        for row in paired[str(t)]:
            assert (row['old'],row['full'],row['fixed'])==(dm,dn,dn)
            assert row['joint']>max(dm,dn)
    return {'star_and_cycle':stars,'paired_extensions':paired,'slabs':slabs.compute(),
            'one_step_growth':[growth(r) for r in (1,3,5)],'fusion_checks':split()}
if __name__=='__main__':print(json.dumps(main(),indent=2))
