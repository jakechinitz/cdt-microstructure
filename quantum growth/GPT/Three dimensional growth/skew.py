"""Periodic cubic lattice quotient with index 14. Independent shape basis."""
import sys
import numpy as np
from itertools import permutations,product
from space import burnside
from math import factorial,comb
from collections import Counter
from scipy.sparse import coo_matrix,save_npz
def canon(x):
    pairs=sorted(zip(x[:7],x[7:]),reverse=True)
    dual=sorted(((v,u) for u,v in pairs),reverse=True)
    choice=max(pairs,dual)
    a,b=zip(*choice)
    return a+b, (1+(pairs!=dual))*int(5040//np.prod([factorial(v) for v in Counter(pairs).values()]))
def build(N):
    # Shift +e_i adds (1,i+1) in Z2 x Z7, -e_i adds (1,-i-1).
    nb=np.array([[(1-k//7)*7+(k+j)%7 for j in (1,2,3,-1,-2,-3)] for k in range(14)])
    for k in range(14):
        assert len(set(nb[k]))==6
        assert np.all(nb[nb[k],(np.arange(6)+3)%6]==k)
        for i in range(6):
            assert np.array_equal(nb[nb[k],i],nb[nb[k,i]])
    p=np.array(list(permutations(range(7))))
    G=np.concatenate((p,p+7),axis=1);G=np.r_[G,(G+7)%14]
    levels=burnside(G,N)
    X=[(0,)*14];M=[1]
    U=[];V=[];W=[]
    left=0
    for n in range(N):
        mid=len(X);seen={}
        for i in range(left,mid):
            x=X[i];idxs={}
            for j in range(14):
                pair=x[j],x[(7+j)%14],j//7
                if pair in idxs:
                    idxs[pair][1]+=1
                else:idxs[pair]=[j,1]
            for j,count in idxs.values():
                y=list(x);y[j]+=1
                key,m=canon(y)
                if key not in seen:
                    seen[key]=len(X);X.append(key);M.append(m)
                w=(2*y[j]+sum(min(y[j],x[v]) for v in nb[j]))/8
                U.append(i);V.append(seen[key]);W.append(w*count*(M[i]/m)**.5)
        assert len(seen)==levels[n+1] and sum(M[mid:])==comb(14+n,n+1)
        left=mid
        print(n+1,len(X),flush=True)
    X=np.asarray(X,np.int8);M=np.asarray(M)
    A=coo_matrix((W,(U,V)),shape=(len(X),len(X))).tocsr()
    A=A+A.T
    diff=np.zeros(len(X));steps=diff.copy()
    for i in range(7):
        for j in nb[i]:
            d=abs(X[:,i]-X[:,j])
            diff+=d;steps+=d>0
    n=X.sum(1)
    D=(14+8*n-diff+.5*steps)/4
    assert abs((A@np.sqrt(M)/np.sqrt(M)-D)[n<N]).max()<1e-10
    tag='skew'+str(N)
    with open(tag+'.npz','xb') as f:
        np.savez_compressed(f,X=X,M=M,D=D,diff=diff,n=n,nb=nb,levels=levels)
    with open(tag+'_A.npz','xb') as f:save_npz(f,A)
if __name__=='__main__':build(int(sys.argv[1]))
