"""Recover each simplex from ten coarse channel areas. Exact local rank and spin counting."""
from patch_exact import *
from itertools import combinations_with_replacement
def area_inverse():
    r=s.symbols("r")
    g=s.eye(4)+r*s.ones(4)
    v=paths(axes)
    H=[]
    for a,b,c in combinations(corners,3):
        B=s.Matrix.hstack(*[s.Matrix(bits(t)) for t in (v[a]^v[b],v[b]^v[c])])
        G=B.T*g*B
        H.append([s.trace(G.adjugate()*B.T*t*B) for t in units])
    J=s.Matrix(H)
    det=s.factor(J.det(method='domain-ge'))
    assert det==1024*r*(3*r+1)**2*(4*r+1)**2
    E=J.subs(r,-s.Rational(1,6))
    print('d(4 area squared)/d(metric) determinant',det,'Euclidean',E.det())
    assert E.inv()*E==s.eye(10)
    print('Lorentzian rank',J.subs(r,-s.Rational(1,3)).rank())
    rows=[]
    for a in range(1,16):
        for b in range(1,16):
            if a&b:continue
            i,j=sum(bits(a)),sum(bits(b))
            rows.append((i+j, i*j*(1-s.Rational(i+j,6))))
    print('size of union, 4 area squared, multiplicities',Counter(rows))
def spin():
    count=0
    for n in combinations_with_replacement(range(1,27),4):
        if len({i%2 for i in n})!=1: continue
        j=[3*u for u in n]
        dim=max(0,min(j[0]+j[1],j[2]+j[3])-max(abs(j[0]-j[1]),abs(j[2]-j[3]))+1)
        forced={(a,b):max(0,2*(j[a]+j[b])-sum(j)) for a,b in combinations(axes,2)}
        assert all(x%6==0 for x in forced.values())
        rem=[2*j[i]-sum(x for k,x in forced.items() if i in k) for i in axes]
        assert len(set(rem))==1 and max(0,rem[0]+1)==dim
        if dim:
            assert 4*(rem[0]//6)+2*sum(x//6 for x in forced.values())==sum(n)
            count+=1
    print('nonempty same-parity bundles through 26 (sorted)',count)
if __name__=='__main__':area_inverse();spin()
