"""Weak, no-slip scalar test on a periodic 4-valent diamond graph. c=a=12*pi*G=1.
All inhomogeneous variables are contrasts, with the constant mode handled separately.
"""
import numpy as np,csv
from pathlib import Path
from scipy.sparse import csr_matrix
from numpy.linalg import norm
here=Path(__file__).resolve().parent
def diamond(m):
    grid=np.indices((m,m,m)).reshape(3,-1).T
    a=len(grid);i=np.arange(a)
    xyz=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    R=grid@(xyz[1:]-xyz[0]);R=np.vstack([R,R+xyz[0]])
    j=np.concatenate([np.ravel_multi_index(((grid+sh)%m).T,(m,m,m)) for sh in np.vstack([np.zeros(3,int),np.eye(3,dtype=int)])])+a
    b=np.arange(4*a)
    B=csr_matrix((np.r_[np.ones(len(b)),-np.ones(len(b))]*np.sqrt(1.5),(np.r_[np.tile(i,4),j],np.r_[b,b])),shape=(2*a,4*a))
    assert (B.getnnz(axis=1)==4).all()
    return B,R
def test():
    dt=1/3
    with open(here/'stock_wave.csv','w',newline='') as stream:
        out=csv.writer(stream);out.writerow('box cells wave_speed static_ratio dust_err rad_err wrong_rad_err bad_start_err correct_growth dust_total rad_total vacuum_total'.split())
        for m in [6,10,16,24]:
            B,x=diamond(m);L=B@B.T
            k=np.sqrt(3)*np.pi/m;mu=6*(1-np.cos(np.pi/m))
            z=np.cos(k*x[:,0]); z/=norm(z)
            assert norm(L@z-mu*z)<1e-12
            c=2*np.arcsin(np.sqrt(mu)*dt/2)/(dt*k)
            # supply a wave-shaped u and infer density from the discrete constraint, without continuum Green functions
            u0=z+.27*np.sin(2*k*x[:,1])/norm(z*np.sqrt(len(z)/2))+.13*np.cos(k*x[:,2])/np.sqrt(len(z)/2)
            rho0=L@u0
            nsteps=int(np.ceil(2*np.pi/np.sqrt(mu)/dt))
            peak=[]
            for w,r,blank in [(0,0,False),(1/3,1/3,False),(1/3,0,False),(0,0,True)]:
                u=u0.copy() if not blank else 0*u0
                rho=rho0.copy();v=0*u0;flux=np.zeros(B.shape[1]);mx=0.
                for t in range(nsteps):
                    # pressure updates the bond current. Continuity and the volume wave use the same incidence.
                    flux+=dt*(B.T@(w*rho))
                    v+=dt*((1-r)*rho-L@u)
                    rho-=dt*(B@flux); u+=dt*v
                    mx=max(mx,norm(L@u-rho)/norm(rho0))
                peak.append(mx)
            assert max(peak[:2])<1e-10
            assert min(peak[2:])>.1
            # zero mode: the graph term sums to zero for any field
            val=[np.sum((1-w)*z*z-L@u0) for w in [0,1/3,-1]]
            assert np.allclose(val,[1,2/3,2])
            xout=[m,len(z),c,k*k/mu,*peak,abs(np.sum(L@u0)),*val]
            print(*xout,flush=True);out.writerow(xout)
if __name__=='__main__':test()
