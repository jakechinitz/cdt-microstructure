"""Coherent growth, reversal, and controls through 40 on the balanced reachable subgraph."""
import numpy as np
from scipy.sparse import diags,bmat,csr_matrix,eye
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from numpy.linalg import norm
from pathlib import Path
here=Path(__file__).resolve().parent
d=np.load(here/'../Native network independent review 2026-12-24/capacity/screen11/energy/active/base.npz')
aut=d['aut'].astype(float)
r=np.loadtxt(here/'native_edges.csv',delimiter=',',skiprows=1,dtype=int)
ids=[np.array([0])];F=[];wt=[aut[:1]]
for _ in range(2):
    i,j,f=r[(r[:,0]==1)&np.isin(r[:,1],ids[-1]),1:].T
    y=np.unique(j);F.append(csr_matrix((f,(np.searchsorted(y,j),np.searchsorted(ids[-1],i))),shape=(len(y),len(ids[-1]))))
    ids.append(y);wt.append(aut[y])
i,j,f,a=np.loadtxt(here/'native_third.csv',skiprows=1,delimiter=',',dtype=int).T
y=np.unique(j);ids.append(y);wt.append(np.load(here/'native_40.npz')['aut'].astype(float))
assert (wt[-1][j]==a).all()
F.append(csr_matrix((f,(j,np.searchsorted(ids[2],i))),shape=(len(y),len(ids[2]))))
print('ordered counts',[(m.sum(),m.nnz) for m in F])
print('parent count distribution',np.unique(np.diff(F[2].indptr),return_counts=True))
def scale(m):return np.asarray(m.sum(axis=0)).ravel()
def unit(v):return v/norm(v)
goal=np.sqrt(np.arange(1,4)*np.arange(2,5))
J=[diags(np.sqrt(wt[k+1]))@m@diags(1/np.sqrt(wt[k])) for k,m in enumerate(F)]
def check(label,A):
    q=np.ones(1);qs=[q];s=[];rev=[]
    for m in A:
        v=m@q;s.append(norm(v))
        u=unit(m.T@v);rev.append(1-(q@u)**2)
        q=unit(v);qs.append(q)
    print(label,'strengths',s,'ratio to first',np.array(s)/s[0],'relative error',np.array(s)*goal[0]/(s[0]*goal)-1,'reverse lost weight',rev)
    return qs,np.array(s)
q0,s0=check('ordered',J)
ia,ja,fa,paired,orphan,sites=np.loadtxt(here/'native_audit.csv',skiprows=1,delimiter=',',dtype=int).T
def convert(frequency):
    return csr_matrix((frequency,(np.searchsorted(ids[3],ja),np.searchsorted(ids[2],ia))),shape=F[2].shape)
assert (convert(fa)!=F[2]).nnz==0 and (2*paired+orphan==fa).all()
print('unmatched',orphan.sum())
for name,w in [('matched only',paired),('each unmatched once',paired+orphan)]:
    B=diags(np.sqrt(wt[3]))@convert(2*w)@diags(1/np.sqrt(wt[2]))
    check(name,[*J[:2],B])
check('equal class',[m.sign() for m in F])
check('sqrt count',[m.sqrt() for m in F])
check('rescale columns by cell count / placements',[m@diags((k+1)/scale(F[k])) for k,m in enumerate(J)])
# A reversible normalized conditional kernel, no direction register and no projection during evolution
q=[np.ones(1)];A=[]
for k,m in enumerate(F):
    T=m@diags(1/scale(m))
    t=np.sqrt(T@(q[-1]**2))
    R=diags(1/t)@T@diags(q[-1])
    assert norm(R@q[-1]-t)<1e-12 and norm(R.T@t-q[-1])<1e-12
    A.append(goal[k]*R);q.append(t)
check('conditional',A)
# Include the no-change term of the reduced model, set g=1, vL=0.1, top reflecting by truncation.
sizes=list(map(len,ids));D=-1.9*np.arange(1,5)
H0=np.diag(D)+np.diag(goal,1)+np.diag(goal,-1)
psi=np.zeros(sum(sizes));psi[0]=1
grid=np.linspace(0,2,81);target=np.abs(np.array([expm(-1j*t*H0)[:,0] for t in grid]))**2
out=[grid,*target.T]
headers=['time']+['ideal'+str(10*i) for i in range(1,5)]
for label,blocks,Q in [('ports',[m*goal[0]/s0[0] for m in J],q0),('conditional',A,q)]:
    h=[[None]*4 for _ in range(4)]
    for k,n in enumerate(sizes):h[k][k]=D[k]*eye(n)
    for k,m in enumerate(blocks):h[k+1][k]=m;h[k][k+1]=m.T
    H=bmat(h,format='csr')
    assert (H-H.T).nnz==0
    Y=expm_multiply(-1j*H,psi,start=0,stop=2,num=len(grid))
    p=np.array([norm(x,axis=1)**2 for x in np.split(Y,np.cumsum(sizes)[:-1],axis=1)]).T
    proj=np.array([abs(x@z)**2 for x,z in zip(np.split(Y,np.cumsum(sizes)[:-1],axis=1),Q)]).sum(axis=0)
    back=norm(expm_multiply(2j*H,Y[-1])-psi)
    err=.5*np.abs(p-target).sum(axis=1)
    print(label,'dim',len(psi),'max TV',err.max(),'max missing',max(1-proj),'back',back,'p(t=.5)',p[20])
    out.extend([*p.T,err,1-proj])
    headers.extend([label+str(i*10) for i in range(1,5)]+[label+'TV',label+'Leak'])
np.savetxt(here/'native_trace.csv',np.array(out).T,delimiter=',',header=','.join(headers),comments='')
