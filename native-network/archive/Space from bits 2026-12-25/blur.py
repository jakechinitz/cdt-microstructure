import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,sys,scipy.sparse as sp
rng=np.random.default_rng(4)
def load(fn):
    b=open(fn,'rb').read();N,m=np.frombuffer(b[:8],np.int32);X=np.frombuffer(b[8:8+32*N]).reshape(N,4);E=np.frombuffer(b[8+32*N:],np.int32).reshape(-1,2)
    A=sp.coo_matrix((np.ones(2*len(E)),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(N,N)).tocsr();d=np.asarray(A.sum(1)).ravel();s=1/np.sqrt(d);return N,m,X,d,sp.diags(s)@A@sp.diags(s)
pts=[]
for fn in sys.argv[1:]:
    N,m,X,d,W=load(fn)
    for l in (2,3,4,6,8,11,15):
        if np.pi*(l+1)/m>1.3:continue
        allw=[];allp=[]
        for ax in range(4):
            a=rng.normal(size=4);a/=np.linalg.norm(a);ch=np.arccos(np.clip(X@a,-1,1));y=np.sin((l+1)*ch)/np.maximum(np.sin(ch),1e-9)
            v=y*np.sqrt(d);v/=np.linalg.norm(v);V=[v];al=[];be=[]
            for k in range(160):
                u=W@V[-1];al.append(u@V[-1]);u-=al[-1]*V[-1]+(be[-1]*V[-2] if be else 0);Q=np.array(V);u-=Q.T@(Q@u);b=np.linalg.norm(u);be.append(b);V.append(u/b)
            e,U=np.linalg.eigh(np.diag(al)+np.diag(be[:-1],1)+np.diag(be[:-1],-1));allw.append(np.arccos(np.clip(e,-1,1)));allp.append(U[0]**2)
        w=np.concatenate(allw);p=np.concatenate(allp)/4;o=np.argsort(w);w,p=w[o],p[o];c=np.cumsum(p);q=lambda x:np.interp(x,c,w)
        med=q(.5);wid=q(.75)-q(.25);k=np.sqrt(l*(l+2))*np.pi/m;pts.append((m,k,med/k,wid/med));
        print('m %d l %2d k %.3f: speed %.4f, half-width/pitch %.4f, still in the narrow peak %.2f'%(m,l,k,med/k,wid/med,p[abs(w-med)<.1*med].sum()))
P=np.array(pts);x=np.log(P[:,1])
for m in np.unique(P[:,0]):
    s=P[:,0]==m;print('m %d: width/pitch grows as k^%.2f'%(m,np.polyfit(x[s],np.log(P[s,3]),1)[0]))
S=np.c_[np.log(P[:,1]),np.log(P[:,0]),np.ones(len(P))];c=np.linalg.lstsq(S,np.log(P[:,3]),rcond=None)[0];print('joint fit: width/pitch = %.2f k^%.2f m^%.2f'%(np.exp(c[2]),c[0],c[1]))
