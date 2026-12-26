"""Actual four-port endpoint wiring. Port p is opposite the vertex of color p.
Intermediate permutations are a circuit for a single collective update.
No claim that intermediate wires are spatial triangulations."""
from growth_local import central
from itertools import permutations,product
from math import factorial
from collections import Counter,defaultdict
import numpy as np
P=list(permutations(range(3)))
def build(M,m,grow):
    k=M*m
    marked=(6*((m+1)**3-m**3))//14 if grow else 0
    assert not grow or (14*marked==6*((m+1)**3-m**3) and marked<=6*m**3)
    # M^3 boxes. Use the same ordered selection inside each box.
    labs=defaultdict(list)
    for q in product(range(M),repeat=3):
        for i,(r,p) in enumerate(product(product(range(m),repeat=3),P)):
            o=tuple(m*u+v for u,v in zip(q,r))
            parity=(sum(o)+sum(p[a]>p[b] for a in range(3) for b in range(a+1,3)))%2
            tagged=i<marked
            for mask in (range(1,16) if tagged else (0,)):
                color=(parity+tagged+mask.bit_count())%2
                labs[q,color].append((o,p,mask))
    # Use lift of spatial torus mod 4 for global vertex color.
    assert k%4==0
    ids={};N=len(labs[(0,0,0),0])*M**3
    for c in range(2):
        for idx,h in enumerate(x for q in product(range(M),repeat=3) for x in labs[q,c]):
            ids[h]=(idx,c)
        assert idx+1==N
    cache={};W=np.full((N,4),-1,dtype=np.int64)
    for (o,p,mask),(idx,c) in ids.items():
        v=[o];y=list(o)
        for a in p:
            y[a]=(y[a]+1)%k;v.append(tuple(y))
        for j in range(4):
            port=(sum(o)+j)%4
            if mask and mask!=(1<<j):
                key=('internal',o,p,mask&~(1<<j),j)
            else:key=tuple(sorted(v[:j]+v[j+1:]))
            if key in cache:
                b,other,r=cache.pop(key)
                assert other!=c and r==port
                u,h=(idx,b) if c==0 else (b,idx)
                assert W[u,port]==-1
                W[u,port]=h
            else:cache[key]=(idx,c,port)
    assert not cache
    validate(W)
    return W
def validate(W):
    N=len(W)
    assert np.all(np.sort(W,axis=0)==np.arange(N)[:,None])
    assert np.all(np.diff(np.sort(W,axis=1),axis=1)>0)
    assert np.all(np.diff(np.sort(np.argsort(W,axis=0),axis=1),axis=1)>0)
    seen={0};stack=[0]
    R=np.argsort(W,axis=0)
    while stack:
        a=stack.pop()
        for v in W[a]:
            for b in R[v]:
                if b not in seen:seen.add(b);stack.append(b)
    assert len(seen)==N
def test(M,m):
    old=build(M,m,False)
    A=build(M,m,True);B=build(M,m+1,False)
    assert A.shape==B.shape
    perm=np.take_along_axis(np.argsort(A,axis=0),B,axis=0)
    result=np.take_along_axis(A,perm,axis=0)
    assert np.array_equal(result,B)
    recovered=np.take_along_axis(result,np.argsort(perm,axis=0),axis=0)
    assert np.array_equal(recovered,A)
    changed=np.count_nonzero(A!=B)
    print('M,m',M,m,'old',2*len(old),'local additions',(len(A)-len(old))//7,
          'new',2*len(A),'old/new records',len(old),len(A),'permuted bonds',changed,'of',A.size)
    print('All three spatial graphs connected, simple, degree 4, balanced. Inverse port error',np.max(abs(recovered-A)))
if __name__=='__main__':
    test(4,1)
    test(4,5)
