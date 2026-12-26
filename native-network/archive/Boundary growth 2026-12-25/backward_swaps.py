"""Conditional extension of the count channel over actual swap adjacency by harmonic continuation.
No direct size edge outside the original catalogue is claimed as an elementary move.
"""
from fifth_reduce import here
where=here/'../Native network independent review 2026-12-24/capacity/screen11'
from scipy.sparse import diags,csr_matrix,bmat
from scipy.sparse.linalg import cg,expm_multiply
from scipy.linalg import expm
from numpy.linalg import norm
import numpy as np,csv
d=np.load(where/'energy/active/base.npz')
N=d['N'];aut=d['aut'].astype(float)
i,j,a,b=d['sw'].T.astype(int)
D=np.bincount(np.r_[i,j],weights=np.r_[a,b],minlength=len(N))
assert np.allclose(a/aut[i],b/aut[j])
w=np.sqrt(a*b);S=csr_matrix((np.r_[w,w],(np.r_[i,j],np.r_[j,i])),shape=(len(N),len(N)))
G=diags(1/np.sqrt(aut))@(diags(D)-S)@diags(1/np.sqrt(aut))
e=np.loadtxt(here/'native_edges.csv',skiprows=1,delimiter=',',dtype=int)
u,i,j,f=e[e[:,0]==1].T
F=csr_matrix((f.astype(float),(j,i)),shape=S.shape)
q=[np.ones(1)];Tlist=[];links=[];C=np.zeros(len(N));classes=[np.where(N==n)[0] for n in [10,20,30]]
for n in [1,2]:
    x=classes[n-1];y=classes[n]
    L=G[y,:][:,y].tocsr()
    T=F[y,:][:,x].toarray()
    boundary=T.sum(axis=1)>0;interior=~boundary
    # solve for fractions per microscopic representative, then return to class weights
    R=T*aut[y,None]
    H=L[interior,:][:,interior].tocsr()
    Z=-L[interior,:][:,boundary]@R[boundary]
    for k in range(T.shape[1]):
        val,info=cg(H,Z[:,k],M=diags(1/H.diagonal()),rtol=1e-12,atol=0)
        assert info==0
        R[interior,k]=val
    res=norm((L@R)[interior])/norm(Z)
    assert res<1e-10 and R.min()>-1e-9
    T=np.maximum(R,0)/aut[y,None]
    T/=T.sum(0)
    p=T@(q[-1]**2)
    assert p.min()>0 and abs(p.sum()-1)<1e-11
    r=np.sqrt(p);B=T*q[-1][None,:]/r[:,None]
    assert max(norm(B@q[-1]-r),norm(B.T@r-q[-1]))<1e-11
    C[y]=(S[y,:][:,y]@r)/r
    print('size',10*(n+1),'boundary',sum(boundary),'harmonic residual',res,'share direct',sum(p[boundary]),'min p',p.min(),'degree',D[y].min(),D[y].max(),'effective C',C[y].min(),C[y].max(),'max delta',max(abs(D[y]-C[y])),flush=True)
    links.append(csr_matrix(B*np.sqrt(n*(n+1))))
    q.append(r)
Q=np.zeros((len(N),3))
for k,y in enumerate(classes):Q[y,k]=q[k]
shape=diags(C)-S
raw=diags(D)-S
assert norm(shape@Q)<1e-10
np.savez_compressed(here/'backward_swap_state.npz',N=N,q=Q.sum(1),C=C,D=D)
growing=bmat([[None,links[0].T,None],[links[0],None,links[1].T],[None,links[1],None]],format='csr')
k=N/10
grid=np.linspace(0,1,21)
with open(here/'backward_swaps.csv','w',newline='') as stream:
    out=csv.writer(stream);out.writerow('lambda shape_scale diagonal t p10 p20 p30 outside distance'.split())
    for lam in [0,2.5]:
        c=8*lam/3-17/4
        J=growing+diags(-1.9*k+c/k)
        target=np.diag(-1.9*np.arange(1,4)+c/np.arange(1,4))+np.diag(np.sqrt([2,6]),1)+np.diag(np.sqrt([2,6]),-1)
        P=np.array([expm(-1j*t*target)[:,0] for t in grid]);tv=abs(P)**2
        for scale,op,label in [(1/np.sqrt(240),shape,'matched'),(1/np.sqrt(240),raw,'bare')]:
            H=J+diags(8*scale/(3*k))@op
            assert (H-H.T).nnz==0
            defect=norm(H@Q-Q@target)
            Y=expm_multiply(-1j*H,Q[:,0],start=0,stop=1,num=len(grid))
            outside=1-(abs(Y@Q)**2).sum(1)
            probs=np.array([norm(Y[:,y],axis=1)**2 for y in classes]).T
            err=.5*abs(probs-tv).sum(axis=1)
            if label=='matched':assert defect<1e-10 and norm(Y-P@Q.T)<1e-9
            print(lam,label,'defect',defect,'max TV',err.max(),'leakage',max(outside),'at 1',probs[-1],flush=True)
            for t,row,z,x in zip(grid,probs,outside,err):out.writerow([lam,scale,label,t,*row,z,x])
