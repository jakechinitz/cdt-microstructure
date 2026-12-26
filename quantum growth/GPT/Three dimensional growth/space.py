"""Exact translation and cubic symmetry reduction of a marked periodic stack array."""
from itertools import permutations,product
from math import comb
from pathlib import Path
import time,sys
import numpy as np
from numba import njit,types
from numba.typed import Dict
from scipy.sparse import coo_matrix,save_npz

def lattice(L):
    pts=list(product(range(L),repeat=3))
    pts.sort(key=lambda x:sum(min(i,L-i)**2 for i in x))
    P=np.array(pts);B=len(P)
    trans=np.array([[pts.index(tuple(t)) for t in (P+a)%L] for a in P])
    rots=[]
    for pi in permutations(range(3)):
        for sign in product([-1,1],repeat=3):
            rots.append([pts.index(tuple(t)) for t in P[:,pi]*sign%L])
    rots=np.unique(rots,axis=0)
    group=trans[:,rots]
    dist=abs(P[:,None]-P[None,:])
    adj=(np.minimum(dist,L-dist).sum(2)==1)
    nb=np.where(adj)[1].reshape(B,-1)
    for p in group.reshape(-1,B):assert np.array_equal(adj[p,:][:,p],adj)
    return group.astype(np.int32),nb.astype(np.int32),P

def burnside(group,N):
    # A pattern fixed by a permutation is constant on each permutation cycle.
    B=group.shape[-1];S=np.zeros(N+1,np.int64)
    for perm in group.reshape(-1,B):
        seen=set();f=np.zeros_like(S);f[0]=1
        for i in range(B):
            if i in seen:continue
            k=0
            while i not in seen:
                seen.add(i);k+=1;i=perm[i]
            for j in range(k,N+1):f[j]+=f[j-k]
        S+=f
    assert np.all(S%(group.size//B)==0)
    return S//(group.size//B)

@njit
def canon(x,G):
    # Lexicographically largest stack vector. The first coordinate must attain the maximum.
    best=G[0,0];maxi=x.max();ties=0
    for i in range(len(x)):
        if x[i]!=maxi:continue
        for t in range(G.shape[1]):
            cand=G[i,t]
            for j in range(len(x)):
                a=x[cand[j]];b=x[best[j]]
                if a<b:break
                if a>b:
                    best=cand;ties=1;break
            else:ties+=1
    key=0
    for i in best:
        h=x[i];key=(key<<(h+1))|((1<<h)-1)
    return key,best,ties

@njit
def expand(X,M,G,nb,idx,offset,count,ip,targets,numer):
    B=nb.shape[0];size=G.shape[0]*G.shape[1]
    new=offset+count
    for ii in range(offset,offset+count):
        x=X[ii]
        start=ip[ii];end=start
        for j in range(B):
            x[j]+=1
            w=2*x[j]
            for v in nb[j]:w+=min(x[j],x[v])
            k,perm,ties=canon(x,G)
            m=idx.get(k,-1)
            if m==-1:
                m=new;new+=1
                idx[k]=m
                for u in range(B):X[m,u]=x[perm[u]]
                M[m]=size//ties
            x[j]-=1
            for pos in range(start,end):
                if targets[pos]==m:
                    numer[pos]+=w;break
            else:
                targets[end]=m;numer[end]=w;end+=1
        ip[ii+1]=end
    return new

def build(L,N):
    t=time.time()
    G,nb,pts=lattice(L);B=len(nb);z=nb.shape[1]
    assert B+N<63
    levels=burnside(G,N)
    print('L,N',L,N,'orbits by shell',levels,flush=True)
    num=int(levels.sum())
    X=np.zeros((num,B),np.int8);M=np.ones(num,np.int32)
    ip=np.zeros(num+1,np.int64)
    maxEdges=int(levels[:-1].sum())*B
    targets=np.empty(maxEdges,np.int32);numer=np.empty(maxEdges,np.int32)
    off=0
    for n in range(N):
        idx=Dict.empty(key_type=types.int64,value_type=types.int64)
        nextoff=expand(X,M,G,nb,idx,off,levels[n],ip,targets,numer)
        off+=levels[n];assert nextoff==off+levels[n+1]
        assert M[off:nextoff].sum()==comb(n+B,n+1)
        print(n+1,nextoff,ip[off],round(time.time()-t,2),flush=True)
    lim=ip[off]
    v=targets[:lim].copy()
    u=np.repeat(np.arange(off,dtype=np.int32),np.diff(ip[:off+1]))
    w=numer[:lim]/(2+z)*np.sqrt(M[u]/M[v])
    A=coo_matrix((w,(u,v)),shape=(num,num)).tocsr()
    A=A+A.T
    n=X.sum(1)
    diff=np.zeros(num,int);steps=np.zeros(num,int)
    for i in range(B):
        for j in nb[i]:
            if i<j:
                d=abs(X[:,i]-X[:,j])
                diff+=d;steps+=(d>0)
    D=(B+(2+z)*n-diff+.5*steps)/(1+.5*z)
    err=A@np.sqrt(M.astype(float))/np.sqrt(M.astype(float))-D
    assert max(abs(err[:off]))<1e-9 and max(err)<1e-9
    assert abs(A[0,1] - B**.5/(1+z/2))<1e-10
    print('checked row sums. dimensions',num,comb(B+N,N),'edges',len(w),flush=True)
    tag=f'box{L}_{N}'
    with open(tag+'.npz','xb') as f:
        np.savez_compressed(f,X=X,M=M,D=D,diff=diff,n=n,nb=nb,pts=pts,levels=levels)
    with open(tag+'_A.npz','xb') as f:save_npz(f,A)
if __name__=='__main__':build(int(sys.argv[1]),int(sys.argv[2]))
