import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import cg
from scipy.spatial import cKDTree
R=40.;s=4/np.sqrt(3);L=int(R/s)+3;g=np.array(np.meshgrid(*[np.arange(-2*L,2*L+1)]*3,indexing='ij')).reshape(3,-1).T
f=g[(g.sum(1)%2)==0]*s/2
A=f;B=f+s/4;ia=np.linalg.norm(A,axis=1)<R+2;ib=np.linalg.norm(B,axis=1)<R+2;P=np.r_[A[ia],B[ib]];na=ia.sum()
tr=cKDTree(P[na:]);dd,ii=tr.query(P[:na],k=4);ok=dd<1.01;r=np.repeat(np.arange(na),4)[ok.ravel()];c=na+ii.ravel()[ok.ravel()];N=len(P)
M=sp.coo_matrix((np.ones(2*len(r)),(np.r_[r,c],np.r_[c,r])),shape=(N,N)).tocsr();dist=np.linalg.norm(P,axis=1)
def solve(src,val=1.):
    out=dist>R;free=~(out|src);x=np.zeros(N);x[src]=val;Lp=4*sp.identity(N,format='csr')-M;b=-(Lp@x)[free];y,info=cg(Lp[free][:,free],b,rtol=1e-9,maxiter=3000);x[free]=y;return x
rng=np.random.default_rng(0);C=np.array([.13,.21,-.17]);sizes=[];As=[]
print('native web: %d cells, 4 links each'%N)
for a0 in (1.2,2.,3.,4.5,6.5):
    x=solve(dist<a0);n=(dist<a0).sum();w=(dist>2*a0)&(dist<25)
    # share = a (1/r - 1/R); fit a, read the scatter
    u=1/dist[w]-1/R;a=(x[w]@u)/(u@u);sh=dist[w];rat=[ (x[w][(sh>q)&(sh<q+2)]/u[(sh>q)&(sh<q+2)]).mean()/a for q in np.arange(np.ceil(2*a0),23,3)]
    far=(dist>12)&(dist<14);v=x[far]/(1/dist[far]-1/R)/a;sizes.append(a0);As.append(a)
    print(' matter radius %.1f (%d cells): a = %.3f, share x r / a at growing distance'%(a0,n,a),' '.join('%.3f'%q for q in rat),'| direction spread %.2f%%'%(100*v.std()))
print(' a against size: exponent %.2f (last three %.2f)'%(np.polyfit(np.log(sizes),np.log(As),1)[0],np.polyfit(np.log(sizes[2:]),np.log(As[2:]),1)[0]))
cand=np.where(dist<9)[0]
for k in (1,5,10,20,40):
    q=[]
    for z in range(4):
        src=np.zeros(N,bool);src[rng.choice(cand,k,replace=False)]=True;x=solve(src);w=(dist>18)&(dist<25);u=1/dist[w]-1/R;q.append((x[w]@u)/(u@u))
    print(' %d single cells spread over radius 9: a per cell %.4f'%(k,np.mean(q)/k))
d=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);dirs=rng.normal(size=(4000,3));dirs/=np.linalg.norm(dirs,axis=1)[:,None]
for k in (.01,.1,.3,1.):
    om=np.arccos(np.abs(np.exp(1j*k*dirs@d.T).mean(1)));print(' light k %.2f per bond: speed %.5f, spread over directions %.1e, blur 0 (exact waves)'%(k,(om/k).mean(),(om/k).std()/(om/k).mean()))
