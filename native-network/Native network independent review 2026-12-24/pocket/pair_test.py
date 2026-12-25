"""Equal-budget comparison, conditional on a time-independent normalized transfer."""
from math import prod
from fractions import Fraction as F
from itertools import pairwise
from math import sqrt
assert __debug__

def routes(k):
    for word in ('012100','011110'):
        yield [int(c) for c in word for _ in range(k)]

def path(T,w):
    return prod(T[j][i] for i,j in pairwise(w))
def check(T,k):
    a,b=routes(k)
    for f in (lambda n:64+5*n,lambda n:4*n):
        assert sum(map(f,a))==sum(map(f,b))
    d,e,h=[T[i][i] for i in range(3)]
    R=path(T,a)/path(T,b)
    X=T[1][2]*T[2][1]/(e*h)
    assert R==X*(d*h/e**2)**k
    return R
def trial():
    for k in [1,2,3,10]:
        a,b=routes(k)
        print("k",k,"events per history",sum(64+5*i for i in a),"bulk loop excess summed",sum(4*i for i in a))
        for h in (12,16,20):
            T=[[F(x) for x in row] for row in [[1,1,0],[1,4,4],[0,4,h]]]
            R=check(T,k)
            if h==16: assert R==F(1,4)
            print('diagonal 1,4,%d, ratio'%h,R)
    cap=.9616*(9-10*104.478/180)
    print("Extra cap pair in the uniform one-angle toy: bits",2*cap,"ratio",2**(2*cap))
    print("Uniform normalized coupling bound for positive semidefinite tridiagonal transfer",1/sqrt(2))

if __name__=="__main__":trial()
