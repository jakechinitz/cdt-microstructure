"""Independent rank-5 implementation of the local mutation test in Space from bits/hist7.cpp."""
from itertools import combinations,permutations
from numba import njit
import numpy as np,csv
P=np.array(list(permutations(range(5))))
sign=np.array([(-1)**sum(a>b for a,b in combinations(p,2)) for p in P],np.int8)
@njit
def set5(A,b,v,P,sign):
    for k,p in enumerate(P):
        A[b[p[0]],b[p[1]],b[p[2]],b[p[3]],b[p[4]]]=v*sign[k]
@njit
def init(A,B,v,P,sign):
    for i,b in enumerate(B):set5(A,b,v[i],P,sign)
@njit
def allowed(A,b):
    m=len(A)
    # For each common triple, compare the other two pairings on each outside pair.
    for i in range(4):
        for j in range(i+1,5):
            c,d=b[i],b[j];k=0;trip=np.empty(3,np.int64)
            for l in range(5):
                if l!=i and l!=j:trip[k]=b[l];k+=1
            H=A[trip[0],trip[1],trip[2]]
            for x in range(m-1):
                u=H[c,x];v=H[d,x]
                if not u or not v:continue
                for y in range(x+1,m):
                    if y==c or y==d or H[x,y]==0:continue
                    p=-u*H[d,y]
                    if p==v*H[c,y] and p==-H[c,d]*H[x,y]:return False
    return True
@njit
def work(A,B,steps,key,P,sign):
    np.random.seed(key);moved=0
    for s in range(steps):
        b=B[np.random.randint(len(B))]
        if allowed(A,b):
            set5(A,b,-A[b[0],b[1],b[2],b[3],b[4]],P,sign)
            moved+=1
    return moved
@njit
def cells(A,C):
    m=len(A);full=(1<<m)-1
    words=np.empty(len(C)*32,np.int64);k=0
    for a in C:
        z=0
        for i in range(m):
            if A[a[0],a[1],a[2],a[3],i]>0:z|=1<<i
        for j in range(16):
            y=z
            for r in range(4):
                if j>>r&1:y|=1<<a[r]
            words[k]=y;words[k+1]=full^y;k+=2
    return np.unique(words)
def run(m,kind,seed,w):
    rng=np.random.default_rng(11000+seed)
    B=np.array(list(combinations(range(m),5)))
    C=np.array(list(combinations(range(m),4)))
    A=np.zeros((m,)*5,np.int8)
    v=np.sign(np.linalg.det(rng.normal(size=(m,5))[B])) if kind=='isotropic' else np.ones(len(B))
    init(A,B,v,P,sign)
    prev=0
    from math import comb
    for n in [0,10,60]:
        moves=work(A,B,len(B)*(n-prev),n+seed*2111,P,sign)
        prev=n
        z=cells(A,C)
        assert len(z)==2*sum(comb(m-1,j) for j in range(5))
        vals=[]
        for rep in range(3):
            x=rng.choice(z,size=min(384,len(z)),replace=False)
            D=np.bitwise_count(x[:,None]^x[None,:])
            K=np.cos(D.astype(float)*(np.pi/m))
            ev,U=np.linalg.eigh(K)
            Z=U[:,-5:]*np.sqrt(np.maximum(0.,ev[-5:]))
            resid=np.linalg.norm(ev[:-5])/np.linalg.norm(ev)
            Z/=np.linalg.norm(Z,axis=1)[:,None]
            err=np.sqrt(np.mean((np.arccos(np.clip(Z@Z.T,-1,1))/np.pi-D/m)**2))
            H=np.bitwise_count(x[:48,None]^z)
            hist=np.bincount(H.ravel(),minlength=m+1)
            ref=np.sin(np.pi*np.arange(m+1)/m)**3
            miss=np.linalg.norm(hist-ref/ref.sum()*hist.sum())/np.linalg.norm(hist)
            vals.append([resid,err,miss])
        w.writerow([m,kind,seed,n,moves,len(z),*np.mean(vals,axis=0)])
if __name__=='__main__':
    with open('mutation.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m start seed sweeps flips events residual distance_error profile_error'.split())
        for m in [12,16,20,24]:
            for kind in ['ordered','isotropic']:
                for seed in [0,1,2]:run(m,kind,seed,w)
                print(m,kind,flush=True);f.flush()
