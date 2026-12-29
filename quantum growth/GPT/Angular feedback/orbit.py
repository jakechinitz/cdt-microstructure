"""Exact 27-bit cube orbit reduction. The finite Hamiltonian sees only n and contacts."""
import numpy as np,sys,time
from pathlib import Path
from numba import njit
from math import comb
from scipy.sparse import coo_matrix,save_npz
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Three dimensional growth'))
from space import lattice
def burn(G):
    total=np.zeros(28,dtype=np.int64)
    for p in G:
        seen=set();s=np.zeros_like(total);s[0]=1
        for i in range(27):
            if i in seen:continue
            l=0
            while i not in seen:
                seen.add(i);i=p[i];l+=1
            s[l:]+=s[:-l]
        total+=s
    assert np.all(total%len(G)==0)
    return total//len(G)
@njit
def assign(T,D):
    labels=np.full(1<<27,-1,np.int32)
    masks=np.empty(D,np.int32)
    sizes=np.zeros(D,np.int32)
    d=0
    for x in range(len(labels)):
        if labels[x]>=0: continue
        assert d<D
        a=x&511;b=(x>>9)&511;c=x>>18
        masks[d]=x
        for h in range(T.shape[2]):
            y=T[0,a,h]|T[1,b,h]|T[2,c,h]
            if labels[y]==-1:
                sizes[d]+=1;labels[y]=d
        d+=1
    assert d==D
    return labels,masks,sizes
@njit
def adjacent(masks,labels,nb):
    D=len(masks)
    n=np.zeros(D,np.int32);hits=n.copy()
    l=np.empty(D*27,np.int32);j=l.copy();w=l.copy()
    ix=0
    for a in range(D):
        x=masks[a]
        for i in range(27):
            h=0
            for k in nb[i]:h+=(x>>k)&1
            if x&(1<<i):
                n[a]+=1;hits[a]+=h
            else:
                l[ix]=a;j[ix]=labels[x|(1<<i)];w[ix]=2+h;ix+=1
    return n,hits//2,l[:ix],j[:ix],w[:ix]
def make():
    G,nb,pts=lattice(3);G=G.reshape(-1,27);dims=burn(G)
    T=np.zeros((3,512,len(G)),np.int32)
    for b in range(27):
        T[b//9,(np.arange(512)>>(b%9))%2==1,:]|=(1<<G[:,b])
    print(len(G),dims.sum(),flush=True)
    labels,masks,M=assign(T,dims.sum())
    n,E,i,j,w=adjacent(masks,labels,nb)
    del labels
    assert np.all(np.bincount(n)==dims)
    assert np.all(np.bincount(n,weights=M)==[comb(27,k) for k in range(28)])
    avg=n*(n-1)*3/26
    assert np.max(abs(np.bincount(n,weights=M*(E-avg))))<1e-5
    q=np.sqrt(M)
    A=coo_matrix((w*q[i]/q[j]/8,(i,j)),shape=(len(q),len(q))).tocsr()
    assert max(abs((A@q)/q-(2*(27-n)+6*n-2*E)/8))<1e-10
    assert max(abs((A.T@q)/q-(2*n+2*E)/8))<1e-10
    A=A+A.T
    print(len(q),A.nnz,M.sum(),flush=True)
    with open('cube.npz','xb') as f:np.savez(f,n=n,E=E,M=M,masks=masks,pts=pts,nb=nb,dims=dims)
    with open('hop.npz','xb') as f:save_npz(f,A)
if __name__=='__main__':make()
