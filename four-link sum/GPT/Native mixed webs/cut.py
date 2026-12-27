"""Independent flat, marked test of f.c split and inverse plus H.9a cut incidence."""
from itertools import permutations,product
from collections import Counter
from pathlib import Path
import csv,json
K=range(4);L=6
O=(0,)*4
def shift(x,f,d):return tuple((a+d*(i==f))%L for i,a in enumerate(x))
class F:
    def __init__(w):
        w.A={x:[shift(x,f,1) for f in K] for x in product(range(L),repeat=4)}
        w.B={x:[shift(x,f,-1) for f in K] for x in w.A}
    def step(w,k,x,g):return (w.A if k>0 else w.B)[x][g] if x!=None else None
    def sides(w,x,f,z):
        for g in K:
            if f==g:continue
            for k in [-1,1]:
                b=w.step(1,w.step(k,x,g),f)
                if b not in (None,x,z) and w.step(-k,b,g)==None:yield k,g,b
    def link(w,x,f,z):
        if x is not None:w.A[x][f]=z
        if z is not None:w.B[z][f]=x
    def add(w,x,f,y):
        z=w.A[x][f];assert z not in (None,x) and y not in w.A
        sides=list(w.sides(x,f,z))
        w.A[y]=[None]*4;w.B[y]=[None]*4
        w.link(x,f,y);w.link(y,f,z)
        for k,g,b in sides:
            if k>0:w.link(y,g,b)
            else:w.link(b,g,y)
    def rem(w,y,f):
        x=w.B[y][f];z=w.A[y][f];assert x!=z and None not in (x,z)
        t=[]
        for g in K:
            if g==f:continue
            for k in [-1,1]:
                b=w.step(k,y,g)
                if b is not None:
                    t.append((k,g,b))
                    if k>0:w.B[b][g]=None
                    else:w.A[b][g]=None
        w.link(x,f,z)
        assert t==list(w.sides(x,f,z))
        del w.A[y],w.B[y]
    def ok(w):
        assert all(w.step(-k,w.step(k,x,g),g)==x for x in w.A for g in K for k in (-1,1) if w.step(k,x,g)!=None)
    def square(w,x,f,g):
        a=w.step(1,w.A[x][f],g);b=w.step(1,w.A[x][g],f)
        if None in (a,b):return 'open'
        return 'agree' if a==b else 'differ'
    def ring(w,x,i,k,j):
        # x+ --i--> b- <--k-- c+ --j--> d- <--i-- e+ --k--> a- <--j-- x+
        b=w.A[x][i];c=w.step(-1,b,k);d=w.step(1,c,j)
        a=w.A[x][j];e=w.step(-1,a,k)
        if None in (a,b,c,d,e):return 'open'
        if w.A[e][i] is None:return 'open'
        if w.A[e][i]!=d:return 'mismatch'
        if len({x,c,e})<3 or len({a,b,d})<3:return 'degenerate'
        return 'closed'
    def stats(w):
        w.ok()
        sq=Counter(w.square(x,f,g) for x in w.A for f,g in permutations(K,2) if f<g)
        h=Counter(w.ring(x,i,k,j) for x in w.A for i,k,j in permutations(K,3) if i<j)
        assert h['closed']%3==0
        return dict(N=len(w.A),arrows=sum(z!=None for row in w.A.values() for z in row),square=dict(sq),hinge_turn=dict(h),hexagons=h['closed']//3)
    def pat(w,x):return tuple(sum(1<<g for g,z in enumerate(a[x]) if z!=None) for a in (w.B,w.A))
if __name__=='__main__':
    w=F();flat=w.stats();w.add(O,0,'y');up=w.stats()
    for g in (1,2,3):assert w.square(shift(O,g,-1),0,g)=='differ'
    w.rem('y',0);assert w.stats()==flat
    w.rem(O,0);down=w.stats();w.add(shift(O,0,-1),0,O);assert w.stats()==flat
    n=0
    for a,b in product(range(16),repeat=2):
        if not a&b:continue
        f=next(i for i in K if a&b&(1<<i))
        sites=[shift(O,i,d) for d,u in [(-1,a),(1,b)] for i in K if u&(1<<i) and i!=f]
        for j,x in enumerate(sites+[O]):w.add(x,f,j)
        assert w.pat(len(sites))==(a,b)
        for j in reversed(range(len(sites)+1)):w.rem(j,f)
        n+=1
    assert w.A==F().A and w.B==F().B
    r=dict(flat=flat,birth=up,death=down,reachable_masks=n)
    print(r)
    with open('cut.json','x') as f:json.dump(r,f,indent=2)
