from dynamics import build
from review import read,sub
from scipy.sparse import diags
from scipy.special import jv
import numpy as np,csv
def test(r,w):
    N=448
    n,i,j,A=build(N);v=n+2
    H=A-diags(2*r*v)
    rad=A.sum(1).A1;lo=min(H.diagonal()-rad);hi=max(H.diagonal()+rad)
    m=(hi+lo)/2;s=.501*(hi-lo)
    B=(H-diags(np.full(len(n),m)))/s
    l=np.arange(int(.25*s+16*np.cbrt(.25*s)+40))
    co=2*(-1j)**(l%4)*jv(l,.25*s);co[0]*=.5
    def step(X,reverse=False):
        c=co.conj() if reverse else co
        a=X;b=B@a;u=c[0]*a+c[1]*b
        for z in c[2:]:
            a,b=b,2*(B@b)-a
            u+=z*b
        assert max(abs((abs(u)**2).sum(0)-1))<1e-9
        return u
    def project(u,k):
        f=np.zeros((N+1,N+1),complex);f[i,j]=u
        a,d,b=np.linalg.svd(f,full_matrices=False)
        y=((a[:,:k]*d[:k])@b[:k])[i,j]
        return y/np.linalg.norm(y),max(0.,1.-d[:k]@d[:k]),np.linalg.norm(u-y)
    K=48
    x=np.exp(-.25*((i-K)**2+(j-K)**2)/K**(2/3));x/=np.linalg.norm(x)
    e0=x@(H@x)
    ref=sub(read('moments.csv'),cap=N,r=r)
    u=np.tile(x[:,None],(1,3)).astype(complex)
    for backward in [False,True]:
        for tick in range(1,len(ref)):
            u=step(u,backward)
            idx=len(ref)-1-tick if backward else tick
            p=abs(u[:,0])**2
            assert abs(p@v-ref[idx]['mean'])<1e-6
            for col,k in [(1,8),(2,32)]:
                y,lost,err=project(u[:,col],k)
                u[:,col]=y
                p=abs(y)**2
                m1=p@v;sd=np.sqrt(p@((v-m1)**2))
                w.writerow([r,k,int(backward),idx*.25,m1/ref[idx]['mean']-1,sd/ref[idx]['sd']-1,1-abs(np.vdot(u[:,0],y))**2,lost,err,np.vdot(y,H@y).real-e0])
        print(r,'reverse' if backward else 'forward',1-abs(np.vdot(u[:,0],u[:,2]))**2,flush=True)
with open('restart.csv','x',newline='') as f:
    w=csv.writer(f)
    w.writerow('r rank reverse t meanerr sderr infidelity discarded localerror energy_drift'.split())
    for r in [.99,.85,1.]:
        test(r,w);f.flush()
