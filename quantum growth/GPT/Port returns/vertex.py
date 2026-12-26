"""Test old/fresh flags, address overlap, projected couplings and numerical size of the budget."""
import numpy as np
import csv
from itertools import product,permutations
from scipy.sparse import coo_matrix
from inventory import routing
def algebra():
    I=np.eye(16)
    def lower(j):
        a=np.zeros_like(I)
        for n in range(16):
            if (n>>j)&1:
                a[n^(1<<j),n]=(-1)**((n%2**j).bit_count())
        return a
    c=[lower(j) for j in range(4)]
    N=[q.T@q for q in c]
    def H(i,j):
        u,v=N[i],N[j]
        return (u+v-I)@(u+v-I)+u+v-2*u@v-c[i].T@c[j]-c[j].T@c[i]
    H2=H(0,1)+H(2,3)
    om=(c[0].T+c[1].T)@(c[2].T+c[3].T)@I[:,0]/2
    assert np.allclose(H2@om,0)
    z=[2*n-I for n in N]
    # Outward old imbalance and transfer old to fresh. At the other end,
    # fresh imbalance and transfer fresh to old. Pairwise orthogonal.
    F=np.array([z[0]@om, 2*c[2].T@c[0]@om, z[3]@om,2*c[1].T@c[3]@om]).T
    assert np.allclose(F.T@F,np.eye(4)) and np.allclose(om@F,0)
    assert np.allclose(H2@F,2*F) and np.allclose(sum(N)@F,2*F)
    print('two-copy bond',np.unique(np.linalg.eigvalsh(H2).round(8),return_counts=True))
    print('flag orthogonality, energy error',abs(F.T@F-np.eye(4)).max(),abs(H2@F-2*F).max())
    print('if use same copy at both ends',(z[0]@om)@(z[1]@om))
    # A distinct flag carried into history is orthogonal. Undo before reset.
    a=(F[:,0]+F[:,1])/np.sqrt(2)
    b=(F[:,2]+F[:,3])/np.sqrt(2)
    def undo(a):
        v=a-om
        return I-2*np.outer(v,v)/(v@v)
    assert np.allclose(undo(a)@a,om)
    print('overlap before and after branch-specific uncompute',a@b,(undo(a)@a)@(undo(b)@b))
    labels=np.array(list(permutations(range(-3,4),4)))
    K2=48-(labels.sum(1)**2-(labels**2).sum(1))/3
    p=np.repeat(np.exp(-.0298668443935*K2),2);p/=p.sum()
    print('extra SWAP reset overlap, H.14 dilation',p@p)
def build(split):
    # Explicit mediator identities, one column per shared opening and per private return.
    E=((0,1),(1,2),(2,3),(3,0))
    X=[x for x in product(range(10),repeat=4) if sum(x)<=9]
    idx={x:i for i,x in enumerate(X)}
    channels={};rows=[];cols=[];amps=[]
    def put(i,name,weight):
        rows.append(i);cols.append(channels.setdefault(name,len(channels)));amps.append(np.sqrt(weight))
    for i,x in enumerate(X):
        for slot,old in routing(x,E).items():
            a,r,ori,b=slot
            if b<0 or not split: choices=[old]
            else:
                choices=[(a,-1,r,b) if r<=x[b] else None,(b,1,r,a) if r<=x[b]+1 else None]
            for n,q in enumerate(choices):
                if q is None: key=('alone',x,slot,n)
                else:
                    j,d,pos,edge=q
                    y=list(x);y[j]+=d
                    assert min(y)>=0
                    key=('shared',min(x,tuple(y)),j,pos,edge)
                put(i,key,1/len(choices))
    M=coo_matrix((amps,(rows,cols)),shape=(len(X),len(channels))).tocsr()
    assert M.nnz==len(rows)
    counts=np.diff(M.tocsc().indptr)
    for name,j in channels.items():
        assert counts[j]==(1 if name[0]=='alone' or sum(name[1])==9 else 2)
    G=(M@M.T).tocsr()
    assert np.allclose(G.diagonal(),[4*sum(x)+4 for x in X])
    for i,x in enumerate(X):
        if sum(x)==9:continue
        assert G[i].nnz==1+4+sum(a>0 for a in x)
        for j,k in enumerate(x):
            y=list(x);y[j]+=1
            expected=k+1
            for m in (x[j-1],x[(j+1)%4]):
                expected+=.5*min(k+1,m) if split else (k+1)*(k<m)
            assert abs(G[i,idx[tuple(y)]]-expected)<1e-11
    return G,X
if __name__=='__main__':
    algebra()
    with open('projected.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('routing graph V norm_squared offdiag_sum return_only'.split())
        for split in [False,True]:
            G,X=build(split)
            print('local split',split,'matrix',G.shape)
            for i,x in enumerate(X):
                if sum(x)<=8:
                    d=G[i,i];a=G[i].sum()-d
                    w.writerow(['split' if split else 'prior',''.join(map(str,x)),4+sum(x),d,a,d-a])
