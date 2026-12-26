"""Root with no outward phase or initial expansion. Vacuum history fixed at the ensemble level."""
from pair_cosmos import D,path,c0,eta,a0
import numpy as np,csv,math
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import eigh_tridiagonal

def test_r(r):
    N=800;vterm=.45
    n=np.arange(N);Y=n+.5*r
    energy,basis=eigh_tridiagonal((vterm-2)*Y,np.sqrt(n[1:]*(n[1:]+r-1)),lapack_driver="stevd")
    for t in [.3,.9,1.6]:
        p=abs(basis@(basis[0]*np.exp(-1j*t*energy)))**2
        w=math.sqrt(vterm*(4-vterm));m=4*math.sinh(.5*w*t)**2/w**2
        avg=Y@p;variance=((Y-avg)**2)@p
        yield [r,t,avg,r*(.5+m),variance,r*m*(1+m),p[-1]]
def from_root(F,v,r):
    # r=number of elementary modes, geometry clock units chosen so D=6piG=2.25.
    # Rest mass fixed by zero total constraint in expectation in the lowest state.
    B=D*r/v
    ub=v*v/(2*D)
    tstart=math.sqrt((a0**3-ub)/D)
    a=np.unique(np.r_[np.geomspace(a0,3,150001),1/np.linspace(31,1,len(F))])
    u=a**3
    Fr=np.interp((31-1/a)*100,np.arange(len(F)),F)
    e=-1+c0*(-np.expm1(-eta*Fr))
    L=cumulative_trapezoid(1/u,e,initial=0.)
    J2=4*D**2*tstart**2+2*cumulative_trapezoid((4*D*L-v*v*L**2)*u+(v*v*L-2*D)*e,u,initial=0.)
    H=np.sqrt(J2)/(3*u);t=tstart+cumulative_trapezoid(1/np.sqrt(J2),u,initial=0)
    # nbar per mode above its zero point, negative-binomial fluctuations
    m=(u/ub-1)*.5
    cv=np.sqrt(m*(m+1)/r)/(m+.5)
    href=np.sqrt(L-e/u)
    tref=math.sqrt(a0**3/D)+cumulative_trapezoid(1/(3*u*href),u,initial=0)
    # common proper time from the respective beginnings
    ix=(t>=tref[0])&(t<=tref[-1])
    da=max(abs(a[ix]/np.interp(t[ix],tref,a)-1))
    err=max(abs(J2-(9*u**2*href**2-(v*u*href**2)**2-v*v))/J2)
    assert err<1.e-8
    assert max(cv)<=1/math.sqrt(r)+1.e-10
    return [v,r,B,ub**(1/3),tstart,H[0],H[-1],href[-1],max(abs(H/href-1)),da,cv[-1],1/math.sqrt(r),err],np.c_[t,a,H,href,L,cv]
if __name__=='__main__':
    with open('pair_width.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('r t mean theory var exact_var top'.split())
        for r in [1,4,16,64]:
            for row in test_r(r):
                assert abs(row[2]/row[3]-1)<1.e-8 and abs(row[4]/row[5]-1)<1.e-7
                w.writerow(row)
    X=np.load(path,allow_pickle=False)
    with open('pair_root.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('input v r B root_a t_start H_start H_end ref_H_end max_Herr max_aerr cv_end scaled_constraint_sd invariant_err'.split())
        for i,F in [('mean',X.mean(0)),*enumerate(X),('off',X[0]*0)]:
            for v,r in ([(.003,1),(.001,1),(.001,64),(.001,4096),(.0003,4096),(.0001,4096)] if i=='mean' else [(.001,4096)]):
                z,curve=from_root(F,v,r)
                w.writerow([i,*z])
                print(i,v,r,np.round(z[6:-1],7))
                if i=='mean' and v==.001 and r==4096:
                    ts=np.linspace(0,z[4],121);u=v*v/(2*D)+D*ts**2;bar=D*ts**2/(2*z[3]**3)
                    early=np.c_[ts,u**(1/3),2*D*ts/(3*u),np.full(len(ts),np.nan),np.zeros(len(ts)),np.sqrt(bar*(1+bar)/r)/(bar+.5)]
                    with open('pair_root_trace.csv','x') as g:
                        np.savetxt(g,np.vstack([early[:-1],curve[np.linspace(0,len(curve)-1,1301).astype(int)]]),delimiter=',',header='t,a,H,H_ref_at_a,L,volume_cv',comments='')
