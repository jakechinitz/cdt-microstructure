"""One r=5 versus two r=3 causal product slabs. No fitted parameters."""
import itertools as it,math,json
from collections import Counter
import numpy as np
def spatial(v):
    if v==7:
        # The 14 facets of the 4D cyclic polytope by supporting hyperplanes.
        # On moment curve the affine functional is a quartic with these four roots.
        s=set()
        for f in it.combinations(range(7),4):
            vals=[math.prod(i-j for j in f) for i in range(7) if i not in f]
            if min(vals)>0 or max(vals)<0:s.add(f)
    else:
        s=set(it.combinations(range(5),4))
        for k in range(5,8):
            f=min(s);s.remove(f)
            s.update((*e,k) for e in it.combinations(f,3))
    assert len(s)==14 and len(set(it.chain.from_iterable(s)))==v
    assert set(Counter(g for f in s for g in it.combinations(f,3)).values())=={2}
    return sorted(s)
def geom(q,r):
    al=(1+3*r*r)/4
    # First q vertices on lower slice, rest on upper.
    D=np.array([[0. if i==j else (1. if (i<q)==(j<q) else al)
                    for i in range(5)] for j in range(5)])
    gram=.5*(D[0,1:,None]+D[None,0,1:]-D[1:,1:])
    assert min(np.linalg.eigvalsh(gram))>0
    vol=math.sqrt(np.linalg.det(gram))/24
    assert abs(vol-math.sqrt((8*al-3) if q in [1,4] else (12*al-7))/96)<1.e-12
    gradients=np.vstack((-np.ones(4),np.eye(4)))
    B=gradients@np.linalg.inv(gram)@gradients.T
    angles={tuple(j for j in range(5) if j not in (i,k)):math.acos(-B[i,k]/math.sqrt(B[i,i]*B[k,k]))
            for i,k in it.combinations(range(5),2)}
    return vol,angles
def history(v,steps,r):
    from collections import defaultdict
    geo={q:geom(q,r) for q in range(1,5)}
    S=spatial(v);walls=Counter();types=Counter();H=defaultdict(list);volume=[]
    for t in range(steps):
        for tet in S:
            for q in range(1,5):
                cell=tuple([(t,i) for i in tet[:q]]+[(t+1,i) for i in tet[q-1:]])
                walls.update(it.combinations(cell,4))
                types[min(q,5-q)]+=1
                vol,angles=geo[q];volume.append(vol)
                for tri,theta in angles.items():H[tuple(cell[i] for i in tri)].append(theta)
    assert set(walls.values())=={1,2}
    assert {w for w,n in walls.items() if n==1}=={tuple((t,x) for x in tet) for tet in S for t in (0,steps)}
    assert types[1]==types[2]==28*steps
    nt=0;ns=0;bits=[]
    for h,theta in H.items():
        t={i for i,_ in h}
        boundary=(len(t)==1 and next(iter(t)) in (0,steps))
        if len(t)==1:ns+=1
        else:nt+=1
        bits.append((1 if len(t)==1 else r)*((.5 if boundary else 1)-math.fsum(theta)/(2*math.pi)))
    assert nt==steps*(2*v+84) and ns==(steps+1)*28
    return dict(vertices_per_slice=v,steps=steps,r=r,N41=types[1],N32=types[2],mixed=nt,
                spatial=ns,volume_a4=math.fsum(volume),angular_log2=math.fsum(bits))
def compute():
    rows=[history(v,k,r) for k,r in [(1,5),(2,3)] for v in [7,8]]
    for i,expected in [(0,10),(2,12)]:
        assert abs(rows[i+1]['angular_log2']-rows[i]['angular_log2']-expected)<1.e-10
        assert rows[i+1]['volume_a4']==rows[i]['volume_a4']
    check={}
    a=2.5273;m=2.3219;ve=math.pi*m**4/24
    for r in [1,3,5,7]:
        al=(1+3*r*r)/4
        f=lambda u,s: (math.sqrt(8*al+s*3)+u*math.sqrt(12*al+s*7))*a**4/(96*(1+u)*ve)
        R=[f(u,s) for u in (.7,1.3) for s in (-1,1)]
        check[r]=dict(interval=[min(R),max(R)],height_41_L=a*math.sqrt(al+3/8))
    return dict(histories=rows,illustrative_calibration=check)
if __name__=='__main__':print(json.dumps(compute(),indent=2))
