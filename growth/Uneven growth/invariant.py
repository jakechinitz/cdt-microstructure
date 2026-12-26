"""Lorentz scalar cross-check using deviations of the Riemann tensor from the
constant-curvature reference. The contraction has cancellations for null radiation."""
from layers import *
def read(y):
    X,s,P,k,u,w,v,r=y
    dx=2*np.pi/len(X)
    f=rhs(y,dx,3.)
    Du,Dw,Dv,Dr=derivative(y[4:],dx)*np.exp(-X)
    b=u+w;c=u-w
    cyc=Du+Dw+(b-k)*(v+r)
    czc=Du-Dw+(c-k)*(v-r)
    F=[f[3]+k*k-1,f[4]+f[5]+b*b-1,f[4]-f[5]+c*c-1,
       k*b-Dv-Dr-(v+r)**2-1,k*c-Dv+Dr-(v-r)**2-1,b*c-v*v+r*r-1]
    Q=(sum(x*x for x in F)-2*(cyc**2+czc**2))/6
    return dict(minimum=Q.min(),maximum=Q.max(),meanabs=np.average(abs(Q),weights=np.exp(X+2*s)))
data=[]
for name in ('clock','dip','unequal','mixed','rate','noisy','pulse'):
    with np.load(here/(name+'_4096.npz' if name in ('clock','dip','unequal') else 'A/'+name+'4096.npz')) as z:
        for t in z.files:data.append(dict(case=name,t=float(t),**read(z[t])))
        print(name,*[list(i.values())[2:] for i in (data[-len(z.files)],data[-1])])
write(here/'scalar.csv',data)
