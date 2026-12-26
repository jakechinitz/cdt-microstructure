"""Check the conditional many-region semiclassical reduction.
The B elimination is evaluated explicitly, without the legacy FCC stencil in the dynamics."""
from predict import *
def star(x):
    m=len(x)
    b=(x+sum(np.roll(x,-1,i) for i in range(3)))/4
    return 2*(m/3)**2*(4*x-b-sum(np.roll(b,1,i) for i in range(3)))
def rhs(z,delta,vac):
    V,P=z
    # Leading symbol of signed symmetric hopping. Written in stable form at small delta.
    c=np.sinc(delta*P/np.pi)
    s=np.sinc(delta*P/(2*np.pi))
    return np.array([-1.5*V*P*c,-vac+.75*(P*s)**2+(4/3)*star(V**(1/6))*V**(-5/6)])
def flow(delta,vac=3.,T=3.,m=6):
    h=initial(m,'mixed')
    z=np.stack([np.ones_like(h),-2*h])
    dt=.005
    measures=[]
    for i in range(round(T/dt)+1):
        if i%50==0:
            v=rhs(z,delta,vac);r=v[0]/(3*z[0]);w=z[0]/z[0].sum()
            means=np.sum(r*w)
            measures.append(dict(t=i*dt,L=z[0].mean()**(1/3),rate=means,scatter=np.sqrt(w.flat@((r-means)**2).ravel())))
        if i==round(T/dt):break
        a=rhs(z,delta,vac);b=rhs(z+dt*a/2,delta,vac)
        c=rhs(z+dt*b/2,delta,vac);d=rhs(z+dt*c,delta,vac)
        z+=dt*(a+2*b+2*c+d)/6
    return measures
if __name__=='__main__':
    o=out('symbol')
    for d in [0,.25,.125,.0625,.03125]:
        r=flow(d);print(d,r[-1],flush=True);save(o/f'run{d}.json',r)
