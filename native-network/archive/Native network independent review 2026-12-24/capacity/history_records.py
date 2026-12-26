"""Exact finite-space spectral check and separate stroboscopic record experiment."""
from history_sim import *
def tests(rule,sw,rw):
    H,sz,E=make(rule)
    even=E%2==0
    N=len(sz)
    U,s,V=np.linalg.svd(H[even,:][:,~even].toarray(),full_matrices=False)
    def dephase(tol):
        m=sum(s>tol)
        group=np.r_[0,1+np.flatnonzero(abs(np.diff(s[:m]))>tol)]
        def norm(Z):
            return .5*np.sum(np.add.reduceat(Z*U[1,:m],group,axis=1)**2,axis=1)
        z=np.zeros(U.shape[0]);z[1]=1;z-=U[:,:m]@U[1,:m]
        p=np.empty(len(E))
        p[even]=z**2+norm(U[:,:m])
        p[~even]=norm(V[:m].T)
        assert abs(p.sum()-1)<1e-9
        return np.array([p[:N].sum(),p[20:N].sum(),p[0],p[:N]@sz/p[:N].sum(),p@E])
    a=dephase(1e-10);err=abs(a-dephase(1e-8)).max()
    print(rule,'long',a,'tol',err,flush=True)
    sw.writerow([rule,*a,err])
    if rule!='sewn':return
    # At each readout the export distinguishes each complete class and one
    # common unfinished result. F[n] is the FIRST complete readout amplitude.
    W=U[:N]
    for period in [pi/4,pi/2,pi]:
        count=round(8*pi/period)
        P=np.zeros((count+1,N));P[0,1]=1
        R=[np.eye(N)];F=[np.zeros((N,N))]
        for n in range(1,count+1):
            R.append(np.eye(N)+(W*(np.cos(n*period*s)-1))@W.T)
            F.append(R[n]-sum((R[n-j]@F[j] for j in range(1,n)),start=np.zeros((N,N))))
            for j in range(1,n+1):P[n]+=(F[j]**2)@P[n-j]
            if n==1:assert np.allclose(P[n],R[n][:,1]**2)
            for mode,c in [('coherent',R[n][:,1]**2),('class_record',P[n])]:
                assert c.sum()<=1+1e-10
                rec=[period/pi,n,n*period/pi,mode,c[1],sum(c[2:20]),sum(c[20:]),c[0],1-sum(c),c@sz/c.sum()]
                rw.writerow(rec)
                if n*period==4*pi:print(rec[:4],np.round(rec[4:],6),flush=True)
if __name__=='__main__':
    par=argparse.ArgumentParser()
    par.add_argument('--prefix',required=True)
    prefix=par.parse_args().prefix
    with open(prefix+'_long.csv','x',newline='') as fl,open(prefix+'_records.csv','x',newline='') as fr:
        w=csv.writer(fl);r=csv.writer(fr)
        w.writerow('rule closed larger smaller closed_N bonds sensitivity'.split())
        r.writerow('period_over_pi tick time_over_pi mode same rearranged larger smaller unfinished closed_N'.split())
        for rule in ('sewn','unit','budget'):
            tests(rule,w,r)
            fl.flush();fr.flush()
