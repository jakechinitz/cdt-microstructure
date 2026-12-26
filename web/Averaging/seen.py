import numpy as np,scipy.sparse as sp,time
from scipy.sparse.linalg import cg
t0=time.time()
def test(L,m,kind='birth'):
    N=L**4;idx=np.arange(N).reshape((L,)*4);A=[];B=[];K=[];  # links a->b, family
    skip=None;c=L//2
    pat=[(c,x,y,z) for x in range(1,m+1) for y in range(1,m+1) for z in range(1,m+1)]
    y={p:N+i for i,p in enumerate(pat)};own={idx[p]:p for p in pat}
    for f in range(4):
        a=idx.ravel();b=np.roll(idx,-1,f).ravel()
        if f==0:
            k=~np.isin(a,list(own));
            if kind=='birth': a,b=a[k],b[k];
            else:
                b=b.copy();tgt=np.roll(np.roll(idx,-1,0),-1,1).ravel();b[~k]=tgt[~k]
        A.append(a);B.append(b);K.append(np.full(len(a),f))
    A=np.concatenate(A);B=np.concatenate(B);K=np.concatenate(K);drop=np.zeros((len(A),4));drop[np.arange(len(A)),K]=1.
    if kind=='birth':
        a2=[];b2=[];d2=[]
        for p in pat:
            q=y[p];u=idx[p];v=idx[(p[0]+1)%L,p[1],p[2],p[3]];a2+=[u,q];b2+=[q,v];d2+=[[.5,0,0,0]]*2
            for f in (1,2,3):
                w=list(p);w[f]+=1;w=tuple(w)
                if w in y: a2.append(q);b2.append(y[w]);e=[0,0,0,0];e[f]=1.;d2.append(e)
        A=np.r_[A,a2];B=np.r_[B,b2];drop=np.r_[drop,d2];N+=len(pat)
    else:
        mv=(K==0)&np.isin(A,list(own));drop[mv,1]=1.   # crossing also moves one along family 1
    n=len(A);D=sp.csr_matrix((np.r_[np.ones(n),-np.ones(n)],(np.r_[np.arange(n)]*2 if 0 else np.r_[np.arange(n),np.arange(n)],np.r_[B,A])),shape=(n,N));M=(D.T@D).tocsr();out=[]
    H=np.zeros((4,4));sol=[]
    for f in range(4):
        r=-D.T@drop[:,f];x=cg(M,r,rtol=1e-9,maxiter=4000)[0];sol.append(drop[:,f]+D@x)
    for f in range(4):
        for g in range(4): H[f,g]=sol[f]@sol[g]
    return H-np.eye(4)*L**4,m**3
print('patch m | seen / averaged: along added rows, across them')
for m,L in ((1,10),(2,10),(3,12),(4,14),(6,16)):
    H,v=test(L,m);print('  births %d (box %d): %.3f  %.3f   %.0fs'%(m,L,-H[0,0]/v,H[1,1]/v,time.time()-t0),flush=True)
for m,L in ((1,10),(2,10),(3,12),(4,14)):
    H,v=test(L,m,'slide');print('  slides %d (box %d): shear seen / averaged %.3f   other changes %.3f %.3f  %.0fs'%(m,L,H[0,1]/v,H[0,0]/v,H[1,1]/v,time.time()-t0),flush=True)
