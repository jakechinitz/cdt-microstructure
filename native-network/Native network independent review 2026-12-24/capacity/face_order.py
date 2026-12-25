"""Transport A-side face clocks across an actual swap. Sum all second swaps
to every unlabelled output class, retaining the identities of the test clocks.
"""
from adjacent_swaps import *
from beginning_audit import ids
from route_symmetry import aut,adj
def obs(S):
    return dict(zip(S,point(web(S))[2]))
def weight(S,m):
    F=obs(S)
    return np.array([sum(len(F[k]&F[j]) for j in (m[:2],m[2:4])) for k in sorted(S)],dtype=int)
def pm(k,T,p):
    a,r=k;i,g=p[a];q=g[r]
    if i<10:return i,q
    TT=adj(T);a,h=TT[i,q]
    return a,h[q]
def pull(X,c):
    T=M[c]
    p=next(aut(adj(X),adj(T)))
    # At X, map each persistent A-side port to the corresponding surface of T.
    V={pm(k,T,p):k for k in X}
    assert len(V)==40
    order=[sorted(T).index(pm(k,T,p)) for k in sorted(X)]
    for m,j in swaps[c]:
        a,b=V[m[:2]],V[m[2:4]]
        assert np.array_equal(weight(T,m)[order],weight(X,(*a,*b)))
        # The new faces at original A ends are the two new faces, even if the iso swaps sides.
        T2=step(T,m)
        order2=[sorted(T2).index(pm(k,T2,p)) for k in sorted(X)]
        yield j,weight(T,m)[order],weight(T2,m)[order2]
def run():
    S=M[en]
    def empty():return np.zeros((40,40),dtype=int)
    from collections import defaultdict
    out=defaultdict(empty);sym=defaultdict(empty)
    counts=Counter()
    for m,c in swaps[en]:
        X=flips(S,m);u=weight(S,m);w=weight(X,m)
        assert np.linalg.matrix_rank([u,w])==2
        for j,v,z in pull(X,c):
            counts[ix[j]]+=1
            out[ix[j]]+=np.outer(u,v)-np.outer(v,u)
            sym[ix[j]]+=np.outer(u+w,v+z)-np.outer(v+z,u+w)
    print('path multiplicities',counts)
    for i in sorted(out):
        rings=sum(analyse(web(M[ids[i]]))[1].values())
        for label,A in [('raw, units tau^2/144',out[i]),('symmetric, units tau^2/576',sym[i])]:
            j,k=np.unravel_index(abs(A).argmax(),A.shape)
            print('target',i,'rings',rings,label,'largest',int(A[j,k]),'clocks',sorted(S)[j],sorted(S)[k],'witness',A[4,6])
    assert counts[4]==72
    assert out[4][4,6]==170 and sym[4][4,6]==865
    # An observable supported on one other class receives no contribution
    # from diagonal terms if inaccessible by a single move.
def compare():
    S=M[en];K=sorted(S);F=obs(S)
    from collections import defaultdict
    totals=defaultdict(Counter)
    def partner(X,k):
        i,q=k;b,h=X[k]
        return b,rot[h][q]
    def idx(X):
        P={partner(X,k):i for i,k in enumerate(K)}
        return [P[partner(S,k)] for k in K]
    for m,c in swaps[en]:
        X=flips(S,m);u=weight(S,m);w=weight(X,m)
        for j,v,z in pull(X,c):
            if ix[j]!=4:continue
            # Both changed faces in each swap have the same incidence
            # score when either is used as the clock, before or after.
            for label,left,right in [('raw A',u,v),('raw B',u,v[idx(X)]),('sym A',u+w,v+z),('sym B',u+w,(v+z)[idx(X)])]:
                C=np.outer(left,right)-np.outer(right,left)
                totals[label]['witness']+=int(C[4,6])
                totals[label]['cells 0,4']+=int(C[:4,16:20].sum())
    print('unlabelled class 4 test at transported clock pair (1,0),(1,2)',dict(totals))
if __name__=='__main__':run();compare()
