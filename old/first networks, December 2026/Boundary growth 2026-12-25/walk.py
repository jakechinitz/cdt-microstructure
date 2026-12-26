"""Independent evaluation of the one-dimensional two-channel walk and two different counts."""
import numpy as np,csv
def step(m,k):
    C=np.array([[np.cos(m),-1j*np.sin(m)],[-1j*np.sin(m),np.cos(m)]])
    U=np.diag(np.exp([-1j*k,1j*k]))@C
    z,X=np.linalg.eig(U)
    i=np.argmin(np.angle(z))
    w=-np.angle(z[i])
    p=abs(C@X[:,i])**2
    return w,p[0],p[1]
if __name__=='__main__':
    with open('walk.csv','x',newline='') as f:
        out=csv.writer(f);out.writerow('m target k w pR pL v flux absolute signed_path stress boost'.split())
        for m in [.02,.1,.3]:
            for v in [.01,.05,.1,.3,.5,.7,.9]:
                k=np.arcsin(np.tan(m)*v/np.sqrt(1-v*v))
                w,r,l=step(m,k);g=r-l
                assert abs(v-g)<1e-12
                gross=(w+abs(k)*(l+r))/m
                count=(w+k*g)/m
                phased=(w-k*g)/m
                e=1e-5
                stress=(w-(step(m,k*np.exp(-e))[0]-step(m,k*np.exp(e))[0])/(2*e))/m
                assert abs(count-stress)<1e-7
                out.writerow([m,v,k,w,r,l,g,count,gross,phased,stress,(1+v*v)/np.sqrt(1-v*v)])
