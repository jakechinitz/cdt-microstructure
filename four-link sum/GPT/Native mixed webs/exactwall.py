"""Exact squared lengths using n_i dot n_j = (4 delta_ij - 1)/3."""
from unfold import *
import sympy as s
def exact(w,ids):
    def d(i,j):
        if i==j:return 0
        if (w.tick[i],i)>(w.tick[j],j):i,j=j,i
        r=w.fwd(i).get(j) or w.ways(i,j,True)
        u=[s.Rational(sum(xs),len(r)) for xs in zip(*r)]
        a=(4*sum(x*x for x in u)-sum(u)**2)/3
        assert abs(float(a)-w.sp(i,j))<1e-8
        return a
    report={}
    for sign in [1,-1]:
        def D(i,j):return d(ids[i],ids[j])+sign*s.Rational(int(w.tick[ids[i]]-w.tick[ids[j]])**2,9)
        G=s.Matrix(5,5,lambda i,j:(D(0,i+1)+D(0,j+1)-D(i+1,j+1))/s.Integer(2))
        B=G[:3,:3]
        row=dict(wall_rank=B.rank(),wall_det=str(B.det()),assigned=str(D(4,5)),six_point_gram_det=str(G.det()))
        if B.det()!=0:
            U=B.inv()*G[:3,3:]
            heights=G[3:,3:]-U.T*B*U
            a,b=map(s.sqrt,heights.diagonal())
            q=U[:,0]-U[:,1];z=(q.T*B*q)[0]+(a+b)**2
            p=U*s.Matrix([b,a])/(a+b)
            bars=[s.simplify(i) for i in (1-sum(p),*p)]
            row.update(flat=str(s.simplify(z)),barycentric=list(map(str,bars)))
            assert 0 in bars
        report[str(sign)]=row
    return report
if __name__=='__main__':
    w=Patch((1,2),3.4)
    ids=[w.ix[tuple(a),tuple(b)] for a,b in json.load(open('unfold.json'))['ids']]
    data=exact(w,ids);print(data)
    with open('wall_exact.json','x') as out:json.dump(data,out,indent=2)
