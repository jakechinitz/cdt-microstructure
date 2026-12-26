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

from scipy.sparse.linalg import splu
rng=np.random.default_rng(0);free=dist<=R;ix=-np.ones(N,int);ix[free]=np.arange(free.sum());Lp=(sp.identity(N,format='csr')-M/4)[free][:,free];Pf=P[free];df=dist[free]
def add(cells,s0,clock=True):
    # each source adds s0*sqrt(1-share) per tick
    st=np.full(len(cells),s0,float);x=None
    for it in range(12):
        b=np.zeros(free.sum());np.add.at(b,ix[cells],st);x,_=cg(Lp,b,rtol=1e-11,maxiter=4000,x0=x)
        if not clock:break
        new=s0*np.sqrt(np.clip(1-x[ix[cells]],0,1));
        if np.abs(new-st).max()<1e-12:break
        st=new
    return x,st
w=(df>18)&(df<25);u=1/df[w]-1/R;far=lambda x:(x[w]@u)/(u@u)
one=far(add(np.array([np.argmin(dist)]),1.,False)[0])

print('pairs again, exact box correction, two strengths')
for s0 in (.05,.005):
    for D in (6.,10.,16.):
        p=np.array([np.argmin(np.linalg.norm(P-np.array([z*D/2,0,0]),axis=1)) for z in(-1,1)]);a_,b_=P[p[0]],P[p[1]];RR=np.linalg.norm(a_-b_)
        inv=1/RR-1/np.sqrt((a_@a_)*(b_@b_)/R**2-2*a_@b_+R**2)
        al=[add(np.array([q]),s0)[1][0] for q in p];_,st=add(p,s0);a=[one*z for z in al];loss=(al[0]+al[1]-st.sum())*one
        print('  s0 %.3f R %.1f ratio %.3f'%(s0,RR,loss/(a[0]*a[1]*inv)))
