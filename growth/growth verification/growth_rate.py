"""Deterministic lapse, joined scale variation and old memory root checks.
No time data are fitted. Width is in units with vacuum Lambda=3.
The number of levels per dyadic interval is the refinement parameter."""
from math import sqrt,log,asin,atanh,exp,expm1
from pathlib import Path
import csv
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
Lambda=3.
def terms(u):
    R=sqrt(1-2*u*u)
    phi=asin(u*u/(1-u*u))
    return R*phi-2*u*atanh(u),-2*atanh(u)-2*u*phi/R,phi/R
def act(a,b,T):
    u=(b-a)/(2*T)
    f,df,g=terms(u)
    return (a+b)*T*(6*f-Lambda*(a*a+b*b)/4)
def root(a,b):
    if a==b:raise ValueError('equal endpoints at nonzero vacuum have no lapse saddle')
    u=brentq(lambda u:24*terms(u)[2]-Lambda*(a*a+b*b),0,.57,xtol=1.e-19)
    return abs(b-a)/(2*u)
def p(a,b,T,side):
    u=(b-a)/(2*T)
    f,df,g=terms(u)
    x=a if side==-1 else b
    return T*(6*f-Lambda*(a*a+b*b)/4)+(a+b)*(side*3*df-T*Lambda*x/2)
def case(m):
    d=1/m**2
    start=m*d
    t=0
    last=None
    interior=[]
    rate=[]
    lapses=[]
    for j in range(m,2*m):
        a,b=j*d,(j+1)*d
        T=root(a,b)
        if j==m:first=(p(a,b,T,-1),T)
        assert abs(act(a,b,T)-act(b,a,T))<1.e-14
        # independent check of the stationary time by centered differencing
        lapses.append(abs(act(a,b,T*(1+1.e-5))-act(a,b,T*(1-1.e-5)))/(2.e-5*T*Lambda*a**3))
        if last:
            r=abs(last[0]+p(a,b,T,-1))/(3*Lambda*a*a*(last[1]+T)/2)
            interior.append(r)
        last=(p(a,b,T,1),T)
        t+=T
        rate.append(log(b/a)/T)
    # eight new cubes of half width. Each contributes half the variation wrt old width.
    joint=abs(last[0]+4*first[0])/(3*Lambda*(2*start)**2*(last[1]+first[1])/2)
    return m,start,d,t,log(2)/t,max(abs(h-1) for h in rate),max(interior),joint,max(lapses),8*t,2**8
def memory(u):
    return 3*u+u**3+3*u*u/(1-u)**2
def old(b):
    return brentq(lambda H:-expm1(-3*H)-b*memory(exp(-3*H)),1.e-9,.2,xtol=1.e-18)
def main():
    with open(here/'growth_rate.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m start d duration H max_H_error interior_EL split_EL lapse_check time8 factor8'.split())
        for m in (4,8,16,32,64,128,256,512):
            row=case(m);w.writerow(row);print(*['%.8g'%x for x in row])
    with open(here/'expanding'/'summary.csv') as f:rows=list(csv.DictReader(f))
    with open(here/'growth_memory.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('regions b observed Hroot asymptotic_H relative_asymptotic_error Lambda_for_root rate_error'.split())
        seen=set()
        for r in rows:
            if r['active']!='1' or r['mix']!='0.5' or r['L'] in seen:continue
            seen.add(r['L']);b=float(r['b']);observed=float(r['h_mean'])
            h=old(b);a=(b/9)**(1/3)
            assert abs(h-float(r['H']))<1.e-13
            row=[2*int(r['L'])**3,b,observed,h,a,a/h-1,3*h*h,observed/h-1]
            w.writerow(row);print(*['%.9g'%x for x in row])
    print('Memory rule from empty auxiliaries, first-step vs geometric ratio')
    for r in (rows[0],rows[-1]):
        b=float(r['b'])
        print(1+3*b,exp(3*old(b)))
if __name__=='__main__':main()
