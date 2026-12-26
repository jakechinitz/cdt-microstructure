"""Second solver: vary the three lengths at every node of a proper-time action.
Exact three-dimensional spatial angle term. Lumped kinetic and volume terms.
No volume or derivative update shared with layers.py."""
from layers import seed,write,here,diagnostic,derivative
import numpy as np
def energy(A,B,C,dx):
    l=.5*dx*(A+np.roll(A,-1))
    dB=np.roll(B,-1)-B;dC=np.roll(C,-1)-C
    b=dB/(2*l);c=dC/(2*l)
    R=np.sqrt(1+b*b+c*c)
    phi=np.arctan(b*c/R)
    S=2*dB*np.arctan(c)+2*dC*np.arctan(b)-4*l*R*phi
    M=-4*phi/R
    U=2*(np.arctan(c)-b*phi/R);V=2*(np.arctan(b)-c*phi/R)
    return S.sum(),np.array([.5*dx*(M+np.roll(M,1)),np.roll(U,1)-U,np.roll(V,1)-V])
def flow(y,dx):
    A,B,C,a,b,c=y
    _,d=energy(A,B,C,dx)
    r=3.-d*y[:3]/(dx*A*B*C)
    r[0]-=b*c/(B*C);r[1]-=a*c/(A*C);r[2]-=a*b/(A*B)
    out=np.empty_like(y);out[:3]=y[3:]
    out[3:]=y[:3]*(.5*r.sum(axis=0)-r)
    return out
def read(y,dx):
    A,B,C,a,b,c=y
    X=np.log(A);s=.5*np.log(B*C/dx**2);P=.5*np.log(B/C)
    return np.array([X,s,P,a/A,.5*(b/B+c/C),.5*(b/B-c/C),derivative(s,dx)/A,derivative(P,dx)/A])
def run(name,n):
    dx=2*np.pi/n
    X,s,P,k,u,w,_,_=seed(name,n,3)
    A=np.exp(X);B=dx*np.exp(s+P);C=dx*np.exp(s-P)
    y=np.stack((A,B,C,k*A,(u+w)*B,(u-w)*C))
    out=[]
    t=0.;steps=0
    with np.load(here/'A'/(name+'4096.npz')) as ref:
        for end in (0.,.25,.5,1.,2.,3.):
            while t<end-1.e-13:
                dt=min(.42*dx*y[0].min(),.02,end-t)
                a=flow(y,dx);b=flow(y+dt/2*a,dx);c=flow(y+dt/2*b,dx);d=flow(y+dt*c,dx)
                y=y+dt/6*(a+2*b+2*c+d)
                t+=dt;steps+=1
            z=read(y,dx);q=ref[str(end)][:,::4096//n]
            er=np.abs(z-q)
            out.append(dict(case=name,n=n,t=end,steps=steps,logError=er[:3].max(),rateError=er[3:6].max(),
                       **diagnostic(z,dx,3.)))
    return out
def verify():
    rng=np.random.default_rng(12)
    abc=rng.uniform(.5,2.,(3,13))
    val,grad=energy(*abc,.31)
    e=0
    for i in range(3):
        for j in range(13):
            q=np.zeros_like(abc);q[i,j]=1.e-5
            diff=(energy(*(abc+q),.31)[0]-energy(*(abc-q),.31)[0])/(2.e-5)
            e=max(e,abs(diff-grad[i,j]))
    print('max independent derivative error',e)
    assert e<1.e-8
if __name__=='__main__':
    verify()
    for name in ('rate','noisy','mixed'):
        allrows=[]
        for n in (128,256,512,1024,2048):
            rows=run(name,n)
            allrows+=rows
            print(name,n,*[f'{rows[-1][k]:.5g}' for k in ('Hmaxerr','Rrms','volCV','Hamiltonian','momentum','logError','rateError')],flush=True)
        write(here/('angular_'+name+'.csv'),allrows)
