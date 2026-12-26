"""Shared bits from uniform angular walls. Distinct from a discrete Hamming ball."""
import numpy as np,csv
from scipy.integrate import quad
pi=np.pi
def overlap(a,b,theta):
    assert (a*a+b*b+2*a*b*abs(np.cos(theta)))<=np.sin(theta)**2
    return 4*a*b/(pi*np.sin(theta))
def local(a,theta,psi):
    # At an equatorial observer with axial alignment cos(psi), projected ball centres
    # are (cos(theta/2), +/- sin(theta/2) sin(psi),0). Uniform local wall on S^2.
    c=np.cos(theta/2);s=np.sin(theta/2)*np.sin(psi)
    q=a/np.hypot(c,s)
    if s<1.e-12:return q,q
    def fn(x):return 2/pi*np.arcsin(min(1.,max(0.,(a-c*x)/(s*np.sqrt(1-x*x)))))
    cross=quad(fn,0,a/c,epsabs=1e-11,limit=100)[0]
    return q,cross
def check():
    rng=np.random.default_rng(231)
    theta=pi/6
    a=.04
    ref=overlap(a,a,theta)
    b=np.array([[np.cos(theta/2),np.sin(theta/2),0,0],[np.cos(theta/2),-np.sin(theta/2),0,0]])
    U=rng.normal(size=(1000000,4));U/=np.linalg.norm(U,axis=1)[:,None]
    print('global',ref,(abs(U@b.T)<a).all(axis=1).mean())
    Z=U[:,:3].copy();Z/=np.linalg.norm(Z,axis=1)[:,None]
    with open('share.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('degrees one shared union union_over_sum direct_one direct_shared'.split())
        for t in [0,2,5,10,15,30,45,60,75,90]:
            angle=t*pi/180;q,c=local(a,theta,angle)
            p=abs(Z@(b[:,:3]*np.array([1,np.sin(angle),1])).T)<a
            q0=p.mean();c0=p.all(axis=1).mean()
            w.writerow([t,q,c,2*q-c,1-c/(2*q),q0,c0])
            print(t,np.round([q,c,2*q-c,1-c/(2*q),q0,c0],6))
if __name__=='__main__':check()
