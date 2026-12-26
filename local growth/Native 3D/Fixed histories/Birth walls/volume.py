"""Excess intrinsic slice volume from the Lorentzian coarea formula."""
from repeat_birth import counts
from math import comb,prod,sqrt
from fractions import Fraction as F
def knots(i):return [v for v in range(6) if v!=i]
def pdf(i,x):
    # Distribution of the linear tick of a uniform point in the simplex
    x=F(x)
    a=knots(i)
    return sum(4*max(F(0),x-u)**3/prod(v-u for v in a if v!=u) for u in a)
def cumulative(i,x):
    x=F(x)
    a=knots(i)
    return sum(max(F(0),x-u)**4/prod(v-u for v in a if v!=u) for u in a)
def volume(k,frac=F(1,2)):
    # Units of clean spatial volume per original event, mid-tick k+1/2.
    ordinary=F(0);delayed=F(0)
    for a in range(k-4,k+1):
        x=k+frac-a
        for r in (1,2,3):
            n=max(0,a+r+1)
            roots=6*n
            accumulated=6*comb(n+1,2)
            ordinary+=((4-r)*roots-4*accumulated)*pdf(5,x)
            delayed+=accumulated*(r*pdf(r+1,x)+(4-r)*pdf(r,x))
    return ordinary/24,delayed/24
if __name__=='__main__':
    # Piecewise cubics. From k=3 on every contributing a >= -1,
    # so the weights are quadratic in k. Check three successive k and
    # four interior rational arguments per polynomial interval.
    for k in range(-4,7):
        for j in range(1,5):
            z=k+F(j,5)
            a,b=volume(k,F(j,5))
            assert a==-b and b==(max(F(0),z+3)**3-max(F(0),z-1)**3)/8
    for i in range(1,6):
        assert cumulative(i,6)==1
        assert sum(pdf(i,F(k)+F(1,2)) for k in range(5))==1
    print('cut, regular change, skip term before lapse factor, net extra volume in clean site units')
    for k in (-4,-3,-2,-1,0,1,2,4,8,16,32,64,128,256):
        a,b=volume(k)
        print(k+.5,a,b,float(a)+sqrt(5/2)*float(b))
