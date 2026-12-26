import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,sys,scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import cg
from scipy.optimize import least_squares
R=[]
for fn in sys.argv[1:]:
    b=open(fn,'rb').read();h=np.frombuffer(b[:64]);m,e,L=int(h[0]),int(h[1]),h[2];X=np.frombuffer(b[64:64+24*m]).reshape(m,3).copy();E=np.frombuffer(b[64+24*m:],np.int32).reshape(-1,2)
    A=sp.coo_matrix((np.ones(2*e),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(m,m)).tocsr()
    nc,lb=connected_components(A);big=np.bincount(lb).argmax();ok=lb==big
    D=X[E[:,1]]-X[E[:,0]];D-=L*np.round(D/L);d=np.asarray(A.sum(1)).ravel();La=sp.diags(d)-A;x=X.copy()
    for a in range(3): # each cell at the average of its neighbours
        dv=np.bincount(E[:,0],D[:,a],m)-np.bincount(E[:,1],D[:,a],m);y,_=cg(La+1e-9*sp.identity(m),dv,rtol=1e-6,maxiter=3000);x[:,a]=X[:,a]+y
    s=1/np.sqrt(d);W=sp.diags(s)@A@sp.diags(s);n=h[5]
    for q in ((1,0,0),(1,1,0),(2,0,0),(2,2,0),(3,0,0),(4,0,0),(3,3,0),(5,0,0),(4,4,0),(6,0,0)):
        ph=2*np.pi*np.array(q+(0,))/n;k=np.sqrt(.75*((ph-ph.mean())**2).sum())
        if k>.75:continue
        f0=np.exp(2j*np.pi*(x@np.array(q))/L)*np.sqrt(d);f0/=np.linalg.norm(f0);S=int(min(400,14*2*np.pi/(k*.577)));f1=W@f0;c=[1.,np.vdot(f0,f1).real];g0,g1=f0,f1
        for t in range(S):g0,g1=g1,2*(W@g1)-g0;c.append(np.vdot(f0,g1).real)
        c=np.array(c);t=np.arange(len(c));w0=np.arccos(np.clip(c[1],-1,1))
        # best single decaying wave
        best=None
        for w in np.linspace(.5*k*.577,1.15*k*.577,14):
            r=least_squares(lambda p:p[0]*np.exp(-abs(p[1])*t)*np.cos(p[2]*t)-c,[.9,.02*w,w])
            if best is None or r.cost<best.cost:best=r
        G,w=abs(best.x[1]),best.x[2];R.append((h[4],k,G/w,w/k,best.x[0],h[3]));print('%s h %.4f k %.3f speed %.4f lost per radian %.4f start share %.2f'%(fn,h[4],k,w/k,G/w,best.x[0]),flush=True)
R=np.array(R);z=(R[:,5]>0)&(R[:,2]>1e-4)
if z.sum()>5:
    M=np.c_[np.ones(z.sum()),np.log(R[z,0]),np.log(R[z,1])];y=np.log(R[z,2]);co,*_=np.linalg.lstsq(M,y,rcond=None);er=y-M@co;cv=np.sqrt(np.diag(np.linalg.inv(M.T@M))*er.var());print('fit: q (growth) %.2f +- %.2f, p (wave) %.2f +- %.2f, C %.2f, scatter %.2f; 61q+16p = %.0f'%(co[1],cv[1],co[2],cv[2],np.exp(co[0]),er.std(),61*co[1]+16*co[2]))
