from itertools import combinations as choose,permutations
from functools import lru_cache
from fractions import Fraction
import csv,collections,sympy as sp
V=tuple(range(5))
E=tuple(choose(V,2))
maps=[[E.index(tuple(sorted((p[i],p[j])))) for i,j in E] for p in permutations(V)]
def orbit(m):
    return {sum(1<<row[i] for i in range(10) if m>>i&1) for row in maps}
def labels(m):return [e for i,e in enumerate(E) if m>>i&1]
reps={}
for m in range(1024):
    if m not in reps:
        for j in orbit(m):reps[j]=m
x=sp.Symbol('x',real=True)
def gram(m,F):
    def d(i,j):return 0 if i==j else x if tuple(sorted((i,j))) in labels(m) else 1
    return sp.Matrix([[d(i,F[0])+d(j,F[0])-d(i,j) for i in F[1:]] for j in F[1:]])
@lru_cache(None)
def det(m,F):return sp.factor(gram(m,F).det())
def status(m,a):
    # 2*Gram determinants. Allow either signature for subfaces if the entire form has one negative.
    if any(det(m,V[:k]).subs(x,a)<=0 for k in range(2,6)):return 'Euclidean'
    if any(det(m,F).subs(x,-a)==0 for k in range(2,6) for F in choose(V,k)):return 'null'
    sig=[1]+[sp.sign(det(m,V[:k]).subs(x,-a)) for k in range(2,6)]
    if sum(1 for u,v in zip(sig,sig[1:]) if u!=v)!=1:return 'Lorentzian'
    return 'OK'
def props(m):
    L=labels(m)
    n=lambda F: sum(a in F and b in F for a,b in L)
    faces=[n(F) for F in choose(V,3)]
    return dict(mask=m,edges=' '.join(str(i)+str(j) for i,j in L),T=len(L),labelled=len(orbit(m)),tri0=faces.count(0),tri1=faces.count(1),tri2=faces.count(2),tri3=faces.count(3),allS_tetra=sum(n(F)==0 for F in choose(V,4)),det2G=str(det(m,V)))
if __name__=='__main__':
    assert len(set(reps.values()))==34
    with open('classes.csv','x',newline='') as out:
        for m in sorted(set(reps.values())):
            z=props(m)
            for a in [1,7,sp.Rational(5,8),sp.Rational(2),sp.Rational(3)]:
                z['at_'+str(a)]=status(m,a)
            if not out.tell():wr=csv.DictWriter(out,fieldnames=z);wr.writeheader()
            wr.writerow(z)
            if z['at_1']=='OK' or z['at_7']=='OK':print(m,z['edges'],z['det2G'],z['at_1'],z['at_7'],z['labelled'],z['allS_tetra'])
