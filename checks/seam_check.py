# Run inside GPT's "Cell additions" folder. Curved opening: copy the bending as well, and solve the energy and momentum rules in the strip.
from extrude import *
def cured(n,method):
    joint,old,mask,dx=prepare(n,method,False)
    A=float(np.exp(joint[0,mask][0]));m=int(mask.sum());f=derivative(old[6:],dx)*np.exp(-old[0])      # bending of the two sizes along the row
    # value at the cut from the two nearest layers (even about the cut)
    e=lambda a:(9*a[0]-a[1])/8
    D=lambda c:(27*(c[0]-(-c[0]))-(c[1]-(-c[1])))/(24*dx*A)       # slope of an odd field at the cut
    bs,bP=D(old[6]),D(old[7]);s0,P0,u0,w0=[e(old[i]) for i in (1,2,4,5)]
    L=m*dx*A;K=2*np.pi/L;fine=np.linspace(0,L,40*m+1)
    v=lambda z:bs/K*np.sin(K*z);r=lambda z:bP/K*np.sin(K*z)
    def k(z,u):return (3-u*u+w0*w0+2*bs*np.cos(K*z)+3*v(z)**2+r(z)**2)/(2*u)
    g=lambda z,u:(k(z,u)-u)*v(z)-w0*r(z)
    h=fine[1];U=[u0]
    for z in fine[:-1]:
        q=U[-1];a=g(z,q);b_=g(z+h/2,q+h/2*a);c=g(z+h/2,q+h/2*b_);d=g(z+h,q+h*c);U.append(q+h/6*(a+2*b_+2*c+d))
    z=(np.arange(m)+.5)*dx*A;u=np.interp(z,fine,U);y=joint.copy()
    y[1,mask]=s0+bs/K**2*(1-np.cos(K*z));y[2,mask]=P0+bP/K**2*(1-np.cos(K*z));y[4,mask]=u;y[5,mask]=w0;y[3,mask]=k(z,u);y[6,mask]=v(z);y[7,mask]=r(z)
    return joint,y,mask,dx,(bs,bP,U[-1]-u0)
def energy(y,dx):
    X,s,P,k,u,w,v,r=y;Dv=derivative(v,dx)*np.exp(-X);Du=derivative(u,dx)*np.exp(-X)
    c=abs(2*k*u+u*u-w*w-2*Dv-3*v*v-r*r-3);V=np.exp(X+2*s);return c.max(),np.average(c,weights=V),abs(Du-(k-u)*v+w*r).max()
if __name__=='__main__':
    for n in (448,896,1792,3584):
        for method in ('metric','angles'):
            a,b,mask,dx,info=cured(n,method)
            for nm,y in (('GPT copy',a),('bending copied',b)):
                e0=energy(y,dx);t=0.;pk=0
                for end in (.2,.5,1.,2.,3.):
                    y=evolve(y,t,end,dx,method,.44);t=end
                d=diagnostic(y,dx,3.);print('%5d %-7s %-15s start energy error max %.2e mean %.2e, momentum %.1e | end peak curvature %.5f%% mean %.5f%% rate %.6f'%(n,method,nm,*e0,100*d['Rmax'],100*d['Rrms'],d['Hmaxerr']),flush=True)
    print('bending at the cut, and closing of the strip',info)
