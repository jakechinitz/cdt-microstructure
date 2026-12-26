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
cand=np.where(dist<9)[0];one=far(add(np.array([np.argmin(dist)]),1.,False)[0]);print('one unit added per tick: a = %.4f bonds'%one)
for s0 in (.001,.01):
    print(' source %.3f:'%s0,' '.join('%d cells %.4f'%(k,np.mean([far(add(rng.choice(cand,k,replace=False),s0)[0]) for _ in range(3)])/k/s0/one) for k in (1,5,10,20,40)))
print(' pairs: loss against a1 a2/R (own share of each source left out of the comparison)')
for D in (6.,10.,16.):
    p=np.array([np.argmin(np.linalg.norm(P-np.array([-D/2,0,0]),axis=1)),np.argmin(np.linalg.norm(P-np.array([D/2,0,0]),axis=1))]);RR=np.linalg.norm(P[p[0]]-P[p[1]]);s0=.05
    al=[add(np.array([q]),s0)[1][0] for q in p];_,st=add(p,s0);a=[one*z for z in al];loss=(al[0]+al[1]-st.sum())*one
    # strength is read from the sources: a = one x amount added
    print('  R %.1f: loss %.3e, a1 a2/R (1 - R/box) %.3e, ratio %.3f'%(RR,loss,a[0]*a[1]*(1/RR-1/R),loss/(a[0]*a[1]*(1/RR-1/R))))
# random web, closed space: the average share is taken off, as in the paper
b=open('w60','rb').read();n,m=np.frombuffer(b[:8],np.int32);X=np.frombuffer(b[8:8+32*n]).reshape(n,4);E=np.frombuffer(b[8+32*n:],np.int32).reshape(-1,2)
A2=sp.coo_matrix((np.ones(2*len(E)),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(n,n)).tocsr();d2=np.asarray(A2.sum(1)).ravel();L2=sp.diags(d2)-A2;tot={}
for z in range(12):
    o=rng.integers(n);src=-d2/d2.sum();src[o]+=1;x,_=cg(L2,src,rtol=1e-8,maxiter=5000);ch=np.arccos(np.clip(X@X[o],-1,1));bn=(ch*m/np.pi).astype(int)
    for r in range(2,29):tot.setdefault(r,[]).append(x[bn==r].mean())
r=np.array(sorted(tot));y=np.array([np.mean(tot[q]) for q in r]);ch=(r+.5)*np.pi/m;law=(np.pi-ch)/np.tan(ch);G=np.c_[law,np.ones(len(r))];c=np.linalg.lstsq(G,y,rcond=None)[0]
q=r<=14;print('random web, law on a closed sphere (1/r near by): average miss %.1f%% for 3 to 14 steps'%(100*np.abs((y[q]-c[1])/(c[0]*law[q])-1)[1:].mean()))
