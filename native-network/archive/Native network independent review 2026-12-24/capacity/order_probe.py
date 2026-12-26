"""Local order checks. These are finite operators and a graph path diagnostic,
not an identification of the spatial deformation generator."""
from itertools import permutations
import numpy as np
from beginning_audit import ids,ix,en,swaps,M,web
from point_test import point
def run():
    I=np.eye(4)
    z=np.diag(np.arange(4)-1.5)
    a=np.diag(np.sqrt([3.,4.,3.]),-1)
    J=[(a+a.T)/2,(a-a.T)/(2j),z]
    def op(i,j):return np.kron(np.kron(i,j),I)
    L=sum(op(j,j) for j in J)
    R=sum(np.kron(np.kron(j,I),j) for j in J)
    T=np.zeros_like(L)
    for i,j,k in permutations(range(3)):
        T+=(1 if (j-i)%3==1 else -1)*np.kron(np.kron(J[i],J[j]),J[k])
    C=L@R-R@L
    assert np.allclose(C,1j*T)
    print('primitive mismatch commutator on 3 spin slots rank',np.linalg.matrix_rank(C),
          'norm',np.linalg.norm(C,ord=2),'triple product error',abs(C-1j*T).max())
    f=lambda j:np.eye(3)[0]-np.eye(3)[j]
    A,B=[np.outer(f(i),f(i)) for i in [1,2]]
    K=A@B-B@A
    assert K[1,2]==1
    print('three-web skeleton, unit undirected swaps, commutator',K.tolist())
    assert set(ix[k] for m,k in swaps[en])=={2,3}
    assert ids[3] not in [k for m,k in swaps[ids[2]]]
    for i in [1,2,3]:
        W=web(M[ids[i]]);q=point(W)[1]
        print('class',i,'number of points',len(q),'bend',sum(q.values())/2,'rings',len(q)+20)
if __name__=='__main__':run()
