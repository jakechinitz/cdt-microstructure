"""Rational verification of finite-time bounds allowing arbitrary self-adjoint continuation.
No eigenvalue rounding. Work in the original raw class coordinates with weight a0/a_i.
"""
from join_clock import *
from fractions import Fraction as F
from math import factorial as fac,isqrt
scale=10**13
def root(x,up=True):
    x=F(x)
    n=isqrt(x.numerator*scale**2//x.denominator)
    return F(n+int(up),scale)
def one(rows,ns,a,h5,b,t,K=32):
    n=174;a=list(map(int,a))
    R={i:{j:int(v) for j,v in r.items()} for i,r in make(rows,'all',h5,b)}
    D=9000000;shift=R[0][0]
    X=defaultdict(dict);A=[]
    for i in range(n):
        row={}
        for j,v in R[i].items():
            if j<n:
                assert R[j][i]*a[i]==v*a[j]
                row[j]=v
            else:
                assert i>=20
                X[j][i]=F(v*a[j],a[i])
        row[i]=row.get(i,0)-shift
        A.append(row)
    # Raw L^\dagger L / D^2 has spectral radius bounded by its maximum absolute row sum.
    s={j:sum(map(abs,r.values())) for j,r in X.items()}
    Lmax=root(max(sum(abs(v)*s[j] for j,v in r.items() if j>=n) for r in R.values())/D**2)
    def norm2(v):
        return sum(F(a[0],a[i])*x*x for i,x in enumerate(v) if x)
    u=[1]+[0]*(n-1);re=[F(0)]*n;im=re.copy()
    leak={}
    for k in range(K+1):
        f=(-1)**(k//2)*(t/D)**k/fac(k)
        p=re if k%2==0 else im
        for i,x in enumerate(u):
            if x:p[i]+=x*f
        if k<=6:
            l2=sum(F(a[0],a[j])*sum(x*u[i] for i,x in r.items())**2 for j,r in X.items())
            if l2:leak[k]=root(l2)/D**(k+1)/fac(k)
        u=[sum(x*u[j] for j,x in r.items()) for r in A]
        if k==6:leak[7]=Lmax*root(norm2(u))/D**7/fac(7)
    assert min(leak)==2
    err=root(norm2(u))*(t/D)**(K+1)/fac(K+1)
    assert err<F(1,10**10)
    dt=sum(z*t**(k+1)/(k+1) for k,z in leak.items())
    da=sum(v*w*t**(k+j+2)*fac(k)*fac(j)/fac(k+j+2) for k,v in leak.items() for j,w in leak.items())
    x=re[0]**2+im[0]**2
    lo=1-min(F(1),root(x)+da+err)**2
    hi=1-max(F(0),root(x,False)-da-err)**2
    v=norm2([0]*20+re[20:])+norm2([0]*20+im[20:])
    l30=max(F(0),root(v,False)-dt-err)**2
    def lower(x):return (x*10**10).__floor__()/10**10
    print('h',h5/5,'beta',b/1e5,'t',str(t),'P leave seed outward round',lower(lo),-lower(-hi),'P30 lower',lower(l30),'internal remainder upper',float(err),'L norm upper',float(Lmax))
    return lo,hi,l30
if __name__=='__main__':
    rows,ns,a,cnt=build()
    for h in [1,5]:
        for t in ([F(1,20),F(1,5),F(3,10)] if h==1 else [F(1,20)]):
            x=one(rows,ns,a,h,26893,t)
            y=one(rows,ns,a,h,0,t)
            if t<=F(1,5):
                assert (x[0]>y[1] if h==1 else y[0]>x[1]) and x[2]>0
