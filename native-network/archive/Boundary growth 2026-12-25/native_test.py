"""Homogeneous closure and the first two reverse-growth tests, with no fit."""
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix,diags,eye
from scipy.sparse.csgraph import dijkstra
from numpy.linalg import norm
from scipy.linalg import expm
import csv
here=Path(__file__).resolve().parent
arc=here/'../Native network independent review 2026-12-24/capacity/screen11/energy/active/base.npz'
data=np.load(arc)
N=data['N'];aut=data['aut'].astype(float);X=data['X']
i,j,a,b=data['sw'].T.astype(int)
assert np.allclose(a/aut[i],b/aut[j])
S=csr_matrix((np.r_[a,b].astype(float),(np.r_[i,j],np.r_[j,i])),shape=(len(N),len(N)))
u,l,h,c=np.loadtxt(here/'native_edges.csv',delimiter=',',skiprows=1,dtype=int).T
assert np.all(c[u==1]%2==0)
def unit(x):return x/norm(x)
def loss(x,q):return norm(x-q*(q@x))/norm(x)
def col(A):return np.asarray(A.sum(axis=0)).ravel()
def mat(q):return np.asarray(q).ravel()
sectors=[np.where(N==n)[0] for n in (10,20,30)]
def swaps(k):
    A=S[sectors[k],:][:,sectors[k]]
    return A.T.tocsr()
def raw(k,mode):
    ii=sectors[k];jj=sectors[k+1]
    x=(N[l]==N[ii[0]])&((u==mode)|(mode==2))
    F=csr_matrix((c[x]/(u[x]+1),(h[x]-jj[0],l[x]-ii[0])),shape=(len(jj),len(ii)))
    J=diags(np.sqrt(aut[jj]))@F@diags(1/np.sqrt(aut[ii]))
    return F,J
def steps(k,q):
    dist=dijkstra(swaps(k),directed=False,indices=np.where(q>0)[0],unweighted=True,min_only=True)
    assert np.isfinite(dist).all()
    return int(dist.max()),np.quantile(dist,[.5,.95])
def native(mode):
    print('\n',names[mode])
    q=np.ones(1);sc=[]
    for k in [0,1]:
        F,J=raw(k,mode)
        i=sectors[k];j=sectors[k+1]
        x=unit(1/np.sqrt(aut[i]));y=unit(1/np.sqrt(aut[j]))
        z=J@q;un=unit(z);sc.append(norm(z))
        print('N',N[i[0]],'placements',col(F).min(),col(F).max(),'targets',np.count_nonzero(col(F.T)),'of',len(j),'reachable',np.count_nonzero(z),'strength',norm(z),'reverse leak',loss(J.T@z,q))
        print(' q_sym forward/reverse leak',loss(J@x,y),loss(J.T@y,x),'best possible squared overlap',np.sum(y[col(F.T)>0]**2),'swap distance max and median/95',steps(k+1,z))
        A=swaps(k+1);M=diags(np.sqrt(aut[j]))@A@diags(1/np.sqrt(aut[j]))
        print(' within-size swap component out of reachable ket',loss(M@un,un),'norm',norm(M@un))
        q=un
    print('ratio',sc[1]/sc[0],'target',np.sqrt(3))
names=['plain','balanced','union']
for mode in range(3):native(mode)
