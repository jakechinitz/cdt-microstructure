"""Checker for a wrapped band of activated four-port tetrahedra.
Implicit coordinate grids are expanded to actual port-by-port connectivity."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from itertools import permutations
from pathlib import Path
import csv
here=Path(__file__).resolve().parent
P=list(permutations(range(3)))
def validate(a,c):
    m=len(a)
    assert np.all(np.diff(np.sort(a,axis=1),axis=1)>0)
    assert a.min()>=0 and a.max()<m
    for j in range(4):
        assert np.array_equal(a[a[:,j],j],np.arange(m))
        assert not np.any(c[a[:,j]]==c)
    G=csr_matrix((np.ones(m*4,dtype=np.int8),a.ravel(),np.arange(0,m*4+1,4)),shape=(m,m))
    assert connected_components(G,directed=False,return_labels=False)==1
def grid(nx,M):
    assert nx%4==0 and M%4==0
    # tetrahedron address in the unsplit mesh = ((x*M+y)*M+z)*6+order
    origin=np.indices((nx,M,M),dtype=np.int32).reshape(3,-1)
    n=6*nx*M*M
    base=origin.sum(axis=0)
    idx=np.arange(n,dtype=np.int32).reshape(-1,6)
    a=np.empty((n,4),np.int32);c=np.empty(n,dtype=np.int8)
    for q,p in enumerate(P):
        u=idx[:,q]
        c[u]=(base+sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))%2
        for j in range(4):
            h=origin.copy();v=list(p)
            if j==0:h[p[0]]+=1;v=v[1:]+v[:1]
            elif j==3:h[p[-1]]-=1;v=v[-1:]+v[:-1]
            else:v[j-1],v[j]=v[j],v[j-1]
            other=np.ravel_multi_index(tuple(h),(nx,M,M),mode='wrap')*6+P.index(tuple(v))
            a[u,(base+j)%4]=other
    validate(a,c)
    return a,c
def insert(n,M=4,m=None):
    if m is None:m=n//8
    old=n-m
    assert m%28==0
    A,c=grid(old,M);B,target=grid(n,M)
    # Replace the last m/14 full source layers, with each patch admitting 14
    # extra cells. Give each original cell the representative mask with bit 0.
    num=(len(B)-len(A))//14;start=len(A)-num
    base=np.arange(start,len(A),dtype=np.int32)
    ids=np.empty((num,16),dtype=np.int32);ids[:,1]=base
    ids[:,2:]=np.arange(len(A),len(B),dtype=np.int32).reshape(num,14)
    # use mask bits indexed by face color, independent of label order
    D=np.empty_like(B);D[:len(A)]=A
    colors=np.empty_like(target);colors[:len(c)]=c
    for mask in range(1,16):
        v=ids[:,mask]
        colors[v]=(c[base]+1+mask.bit_count())%2
        for j in range(4):
            bit=1<<j
            if bit!=mask:
                D[v,j]=ids[:,mask^bit]
            else:
                nb=A[base,j].copy()
                sel=nb>=start;nb[sel]=ids[nb[sel]-start,bit]
                D[v,j]=nb;D[nb,j]=v
    validate(D,colors)
    # End-stage rewire, retaining all old physical IDs at their old coordinates.
    order=np.arange(len(B),dtype=np.int32)
    for a in (0,1):
        order[len(A)+np.flatnonzero(target[len(A):]==a)]=len(A)+np.flatnonzero(colors[len(A):]==a)
    assert np.array_equal(colors[order],target)
    new=np.empty_like(B);new[order]=order[B]
    validate(new,colors)
    left=np.flatnonzero(colors==0)
    changed=0
    for j in range(4):
        a,b=D[left,j],new[left,j]
        perm=np.argsort(a)[np.argsort(np.argsort(b))]
        changed+=np.count_nonzero(a!=b)
        assert np.array_equal(a[perm],b) and np.array_equal(b[np.argsort(perm)],a)
    # Identify cohort by the new physical IDs and verify the full grid quotient.
    cohort=(order>=len(A)).reshape(n,6*M*M)
    assert np.all(cohort==cohort[:,:1]) and cohort[:,0].sum()==m
    labels=np.arange(len(B))//(6*M*M)
    off=(labels[B]-labels[:,None])%n
    assert np.all((off==0)|(off==1)|(off==n-1))
    assert np.all(np.sum((off==1).reshape(n,-1),axis=1)==2*M*M)
    return cohort[:,0],dict(n=n,old=len(A),balls=num,after=len(B),changed=changed,enteringBonds=np.sum((new[:len(A)]>=len(A))),addedLayers=m)
if __name__=='__main__':
    rows=[]
    for n in (224,448,896,1792,3584,7168):
        band,data=insert(n)
        print(data,flush=True);rows.append(data)
        with (here/f'band{n}.npy').open('xb') as f: np.save(f,band)
    with (here/'wiring.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
