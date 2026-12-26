"""Free scale evolution by stationarity at fixed proper time. No prescribed final size.
Treat integer counts as readouts here. See growth_rate.py for fixed-quantum crossings."""
from growth_rate import terms,here
from math import log,exp,atanh
from scipy.optimize import brentq
import csv
def solve(m,vacuum,sign,duration,block=.8):
    # width starts at block/m. Local clock increment does not depend on H.
    a=block/m;initial=a
    dt=.5/m
    def pm(a,b,side):
        u=(b-a)/(2*dt);f,df,g=terms(u)
        return dt*(6*f-vacuum*(a*a+b*b)/4)+(a+b)*(side*3*df-dt*vacuum*(a if side<0 else b)/2)
    def constraint(a,b):
        return 24*terms((b-a)/(2*dt))[2]-vacuum*(a*a+b*b)
    def first(a):
        if vacuum==0:return a
        return a+2*dt*sign*brentq(lambda u:constraint(a,a+2*dt*u*sign),0,min(.49,.95*a/(2*dt)),xtol=1e-17)
    cells=1;growth=[1.];hs=[];split=0;calls=0
    # Null ray through centers in the x direction. Track its position in units
    # of the initial macro width. The scale and conformal distance are separate.
    x=0.;shift=0.;err=0.
    oldp=None
    for i in range(round(duration/dt)):
        if oldp is None:b=first(a)
        else:
            lo=max(-.49,-.95*a/(2*dt))
            u=brentq(lambda z:oldp+pm(a,a+2*dt*z,-1),lo,.49,xtol=1.e-17,maxiter=400)
            b=a+2*dt*u
        calls+=1
        err=max(err,abs(constraint(a,b))/(3*(a*a+b*b)))
        hs.append(log(b/a)/dt)
        oldp=pm(a,b,1)
        # straight null segment, continuing through identical adjacent blocks
        # at common wall time. x counts initial block widths from the left boundary.
        u=(b-a)/(2*dt)
        elapsed=0.
        while elapsed<dt:
            fractional=x*cells-int(x*cells+1.e-10)
            width=a+2*u*elapsed
            hit=(1-fractional)*width/(1-u)
            step=min(hit,dt-elapsed)
            if step==hit:x=(round(x*cells-fractional)+1)/cells
            else:x+=(1+u-2*u*fractional)*step/(width+2*u*step)/cells
            elapsed+=step
        if b>=2*initial:
            b/=2;cells*=2;split+=1;oldp/=4
        growth.append(cells*b/initial)
        a=b
    # only now compare to continuum
    H=sign*(vacuum/3)**.5
    s=duration if H==0 else (1-exp(-H*duration))/H
    return [m,vacuum,sign,duration,split,growth[-1],log(growth[-1])/duration,max(abs(y-H) for y in hs),err,x*initial,abs(x*initial/s-1)]
def main():
    out=[]
    for L,sign,T in [(3,1,5),(0,1,5),(3,-1,1),(0.75,1,5),(6,1,3)]:
        for m in (8,16,32,64,128,256):
            row=solve(m,L,sign,T)
            if m in (8,32,256):print(*['%.8g'%i for i in row])
            out.append(row)
    with open(here/'growth_free.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m Lambda sign duration splits width_ratio rate max_rate_error lapse_residual null_distance null_relative_error'.split());w.writerows(out)
if __name__=='__main__':main()
