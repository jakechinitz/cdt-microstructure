"""Ritz return estimate allowing all higher sectors. q=-1.98, h=0.25."""
import numpy as np,sys,csv
from scipy.sparse.linalg import eigsh
from scipy.sparse import load_npz, diags
def work(tag,q):
    data=np.load(tag+'.npz')
    n=data['n'];N=n.max();B=data['X'].shape[1]
    A=load_npz(tag+'_A.npz')
    H=diags(q*n)-A;del A
    start=np.zeros(len(n));start[0]=1
    e,F=eigsh(H,k=2,v0=start,which='LA',tol=1.e-12,ncv=16)
    e=e[::-1]; F=F[:,::-1];res=np.linalg.norm(H@F-F*e,axis=0)
    C2=(N+B*.25)*(N+1)
    tail=np.sum(F[n==N]**2,axis=0)
    r2=C2*tail+res**2
    c=abs(F[0])
    t=2*np.pi/(e[0]-e[1])
    print(tag,e,c**2,res,tail,r2,'t',t,flush=True)
    # Use a unit vector in span(f0,f1). Optimize the angle certificate only.
    a=np.linspace(0,np.pi/2,20001)
    z=np.column_stack([np.cos(a),np.sin(a)])
    delta=t*np.sqrt((z*z)@r2)
    angles=2*np.arccos(z@c)+2*np.arcsin(np.minimum(1,delta/2))
    i=angles.argmin();low=np.cos(min(np.pi/2,angles[i]))**2
    print('angle,lower',angles[i],low,flush=True)
    return [tag,N,*e,*c**2,*res,*tail,*r2,t,a[i],angles[i],low]
if __name__=='__main__':
    with open('echo.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('box N E0 E1 weight0 weight1 residual0 residual1 top0 top1 errSq0 errSq1 t angle boundAngle lowerP'.split())
        for tag in ('skew18','box3_10','box3_11'):
            w.writerow(work(tag,-1.98));f.flush()
