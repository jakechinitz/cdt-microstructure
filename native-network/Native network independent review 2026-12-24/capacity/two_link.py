"""Two-connection controls, independent of any CDT data or measured coupling.
Run python -B two_link.py. The primitive fusion, virtual modes and persistent
orbitals are separate tests, not one tensor-product count.
"""
from itertools import permutations,combinations
from math import sin,cos,pi,sqrt
import numpy as np
from scipy.linalg import expm,block_diag
I=np.eye
def close(x,y):
    err=np.max(abs(x-y))
    assert err<1e-11,err
    return float(err)
pairs=[[(0,1),(2,3)],[(0,3),(2,1)]]
def mats():
    return [np.array([[(j in xy)/sqrt(2) for xy in g] for j in range(4)]) for g in pairs]
def wedge(M):
    return np.array([np.linalg.det(M[list(l)]) for l in combinations(range(4),2)])
def vacuum():
    m,n=mats();T=n.T@m
    close(T,np.ones((2,2))/2)
    print('bond overlap',T.tolist(),'singular values',np.linalg.svd(T,compute_uv=False))
    print('virtual vacuum overlap',wedge(n)@wedge(m))
    close(wedge(n)@wedge(m),0)
    for g,J in zip(pairs,[m,n]):
        close(J.T@J,I(2))
        h=2*I(4)
        for i,j in g:h[i,j]=h[j,i]=-1
        close(h,I(4)+2*(I(4)-J@J.T))
    # Orthogonality disappears after decoding each graph frame.
    def frame(J):
        d=np.diag([1,-1,1,-1])
        return np.column_stack([J,d@J])
    close(wedge(frame(n).T@n)@wedge(frame(m).T@m),1)
    print('history overlap in common frame',wedge(frame(n).T@n)@wedge(frame(m).T@m))
    # Frame lift for all endpoint modes
    B,C=frame(m),frame(n);R=C.T@B
    close(R.T@R,I(4));print('endpoint recoupling in +/- bond basis',R.round(6).tolist())
    close(R[:2,:2],T)
    return m,n,T
def swap(i,j):
    a=list(range(4));a[i],a[j]=a[j],a[i]
    return I(256)[np.arange(256).reshape((4,)*4).transpose(a).ravel()]
def primitive():
    # spin 3/2 positive matching. Four distinguishable spin slots in aligned frames.
    z=np.diag(np.arange(4)-1.5)
    Jplus=np.diag(np.sqrt([3.,4.,3.]),-1)
    K=2.25*I(16)-np.kron(z,z)-.5*(np.kron(Jplus,Jplus.T)+np.kron(Jplus.T,Jplus))
    e,v=np.linalg.eigh(K)
    close(e,np.repeat([0,3,5,6],[7,5,3,1]))
    bright=v[:,:7];dark=v[:,7:]
    h=K@(2*K-9*I(16))@(K-5*I(16))/18
    close(I(16)-2*h,I(16)[np.arange(16).reshape(4,4).T.ravel()])
    bases=[np.kron(bright,bright),np.column_stack([np.kron(bright,dark),np.kron(dark,bright)]),np.kron(dark,dark)]
    W=swap(1,3);Z=swap(0,2);P=swap(0,1)@swap(2,3)
    new=[W@b for b in bases]
    print('fusion sectors by number of nonmaximal pairs')
    T=np.zeros((256,256))
    N0=np.zeros_like(T);N1=np.zeros_like(T)
    PA=[];PB=[]
    for j,(b,c) in enumerate(zip(bases,new)):
        tr0=np.trace(b.T@P@b);tr1=np.trace(c.T@P@c)
        close(b.T@b,I(b.shape[1]))
        close(c@c.T,(Z@b)@(Z@b).T)
        close(c@c.T@W@b,W@b)
        overlap=c.T@b
        sig=np.linalg.svd(overlap,compute_uv=False)
        A=b@b.T;B=c@c.T
        T+=B@A; N0+=j*A; N1+=j*B
        PA.append(A);PB.append(B)
        limit=round(b.shape[1]-abs(tr0-tr1)/2)
        assert limit==sum(sig>1.e-9)
        print('symmetry upper bound on rank',limit,'mean first switch at pi/2',np.mean(np.sin(pi/2*sig)**2))
        print('sector',j,'dim',b.shape[1],'rank of unchanged-slot projection',sum(sig>1e-9),'traces',round(tr0),round(tr1),'mean retained fraction',np.mean(sig**2))
        if j==0:
            close(tr0,49);close(tr1,7)
            assert sum(sig>1e-9)==28
            print('bright singular spectrum',np.unique(sig.round(8),return_counts=True))
        if j==1:
            close(tr0,-42);close(tr1,0)
    # These are two genuine sectorwise unitary transports if a side is chosen.
    # They are interchanged by the symmetry which fixes both initial bonds.
    close(P@W@P,Z)
    close(W@W,I(256));close(Z@Z,I(256))
    print('endpoint swaps map every sector exactly; neither is exchange-neutral')
    B=(W+Z)/2
    for name,R in [('same sector overlap',T),('coherent endpoint average',B)]:
        close(P@R,R@P);close(W@Z@R,R@W@Z)
        close(N1@R,R@N0)
        assert np.linalg.norm(R,ord=2)<1+1e-11
        H=np.block([[I(256),-R.T],[-R,I(256)]])
        N=block_diag(N0,N1)
        close(H@N,N@H);close(H,H.T)
        e,V=np.linalg.eigh(H)
        U=(V*np.exp(-.5j*pi*e))@V.T
        print(name,'rank by sector',[np.linalg.matrix_rank(b.T@R@a,tol=1e-9) for a,b in zip(bases,new)],'minimum energy',e[0])
        assert min(e)>-1.e-10
        print('unitarity error',close(U.conj().T@U,I(512)),'count commutator',close(U@N,N@U))
        # A complete measurement of matching sector would be a different model.
        # Check the joint graph evolution against each singular-mode prediction.
        for a,b in zip(bases,new):
            C=b.T@R@a
            got=np.linalg.norm(U[256:,:256]@a)**2/a.shape[1]
            close(got,np.mean(np.sin(pi/2*np.linalg.svd(C,compute_uv=False))**2))
    # A four-port tetrahedron glued to three untouched spectators has
    # maximally mixed one-slot marginals for every singlet codeword.
    print('same-sector average at pi/2 on four independent maximally mixed slots',
          np.mean(np.sin(pi/2*np.linalg.svd(T,compute_uv=False))**2))
    # Keep every temporary fusion output and change the pairing.
    # The next positive coupling is a dimensionless probe, not a Wick rotation.
    K0=np.kron(K,I(16))+np.kron(I(16),K)
    K1=W@K0@W
    close(Z@K0@Z,K1)
    N=block_diag(N0,N1)
    for c in [0.,1.]:
        H=np.block([[I(256)+c*K0,-I(256)],[-I(256),I(256)+c*K1]])
        e,V=np.linalg.eigh(H)
        assert min(e)>-1.e-10
        U=(V*np.exp(-.5j*pi*e))@V.T
        close(U.conj().T@U,I(512))
        close(U.T,U)
        for G in (P,W@Z):close(block_diag(G,G)@H,H@block_diag(G,G))
        assert np.linalg.norm(N@H-H@N)>1
        print('all outputs, mismatch strength',c,'unitarity',close(U.conj().T@U,I(512)),
              'mean switch by initial sector',[float(np.linalg.norm(U[256:,:256]@a)**2/a.shape[1]) for a in bases])
        if c==0:close(U[256:,:256],I(256))
        # Any persistent scalar or internal charge on a spectator commutes
        # for either graph and any c. It need not commute in other couplings.
def evolution(m,n,T):
    # scalar mark on each of two bonds (tensor with internal Q if spectator).
    # The symmetric real hopping block need not be unitary itself.
    u=np.array([1.,1.])/sqrt(2);d=np.array([1.,-1.])/sqrt(2)
    M=np.block([[I(2),-T.T],[-T,I(2)]])
    U=expm(-1j*pi/2*M)
    close(U.conj().T@U,I(4))
    def pr(V,x):
        G=V.shape[0]//2
        return float(np.linalg.norm(V[G:,:G]@x)**2)
    print('bond-only switch probabilities at pi/2',*[pr(U,x) for x in (u,d,I(2)[0])])
    close(np.array([pr(U,x) for x in (u,d,I(2)[0])]),np.array([1,0,.5]))
    # Fixed physical endpoint space. Conditional Hamiltonians share the same
    # pairing data as the geometry. The relative scale is an explicit control.
    S=np.array([[0.,1.],[1.,0.]])
    rel=m@d;uni=m@u
    close(n.T@rel,np.zeros(2))
    transition=np.diag([0.,1.])
    for D in [0.,1.,2.,4.]:
        H=np.kron(I(2)-S,I(4))+D*block_diag(I(4)-m@m.T,I(4)-n@n.T)
        V=expm(-1j*pi/2*H)
        close(V.conj().T@V,I(8))
        close(pr(V,uni),1)
        pred=sin(pi/2*sqrt(1+D**2/4))**2/(1+D**2/4)
        close(pr(V,rel),pred)
        close(pr(V,m[:,0]),.5*(1+pred))
        print('gap/hop',D,'uniform,relative,localized',*[round(pr(V,x),9) for x in (uni,rel,m[:,0])])
        # Direct sum of vacuum and one mark with a spectator Q fiber
        K=block_diag(I(2)-S,np.kron(H,I(9)))
        N=block_diag(np.zeros((2,2)),I(72))
        close(K@N,N@K);close(K,K.T)
        for perm in [(1,0,3,2),(3,2,1,0),(2,3,0,1)]:
            A=np.kron(I(2),I(4)[list(perm)])
            close(A@H,H@A)
        # geometry probability current and same-sector continuity
        y=expm(-.42j*H)@np.r_[m[:,0],np.zeros(4)]
        P=np.kron(transition,I(4))
        close(1j*y.conj()@(H@P-P@H)@y,2*np.imag(y[4:].conj()@H[4:,:4]@y[:4]))
        close(2*np.real(np.conj(y)*(-1j*H@y)),(2*np.imag(np.conj(y[:,None])*H*y[None,:])).sum(axis=1))
    # distinguish interaction from a graph-dependent basis change
    R=np.eye(4)[[0,3,2,1]]
    F=block_diag(I(4),R)
    B=I(4)-m@m.T
    a=F@(np.kron(I(2)-S,I(4))+np.kron(I(2),2*B))@F.T
    close(a[4:,4:],I(4)+2*(I(4)-n@n.T))
    close(pr(expm(-1j*pi/2*a),rel),1)
    print('exactly transported reference Hamiltonian has no state-dependent change in switch odds')
def histories():
    words=np.array(list(permutations(range(-3,4),4)))
    k=48-(words.sum(axis=1)**2-(words**2).sum(axis=1))/3
    w=np.exp(-.0298668443935*k);w/=sum(w)
    keep=np.array([w[words[:,0]!=a].sum() for a in range(-3,4)])
    print('exclusion retained probability',keep,'D range',min(-np.log(keep)),max(-np.log(keep)))
    close(keep.mean(),6/7)
    print('addressed record overlap, two independent sites, equal exclusion m=0',keep[3])
    # Single-site defect/vacuum overlap vs location alternatives on two sites
    x=np.sqrt(w);y=x*(words[:,0]!=0)/np.sqrt(keep[3])
    close((x@y)**2,keep[3])
    print('single addressed vacancy vs exclusion overlap',x@y)
    print('two-cell mark left/right overlap after 10 independent exports',keep[3]**10)
    # Controls on orthogonal retained positions. Comparing aligned records
    # is just comparing two factors, so no large environment matrices.
    close((x@x)*(y@y),1)
    print('location-aware reversible sorting, free-branch overlap',(x@x)*(y@y),
          'fixed-slot vacuum vs one-mark overlap',(x@x)*(x@y))
    print('local density ranks (both orientations)',2*len(words),2*sum(words[:,0]!=0))
    # Explicit coherence recovery on two orthogonal retained addresses
    # using the binary sufficient statistic. A graph-only operation on
    # history cannot change the overlap. A controlled reordering can.
    a=np.sqrt([keep[3],1-keep[3]]);b=np.array([1.,0.])
    before=np.vstack([np.kron(b,a),np.kron(a,b)])/sqrt(2)
    flip=I(4)[[0,2,1,3]]
    after=np.vstack([before[0],flip@before[1]])
    close(before@before.T,np.array([[1.,keep[3]],[keep[3],1.]])/2)
    close(after@after.T,np.ones((2,2))/2)
    close(flip@after[1],before[1])
    # A globally sorted pair loses its relative location in the history.
    # Its address can be restored only with the retained control.
def clocks():
    # Equal endpoint sampling is an explicit clock ansatz, not a postulate.
    A=np.array([[int(x in pair) for x in range(4)] for g in pairs for pair in g])
    close(A@np.array([1,-1,1,-1]),0);close(np.array([1,1,-1,-1])@A,0)
    assert np.linalg.matrix_rank(A)==3
    print('uniform endpoint lapse map rank',np.linalg.matrix_rank(A))
    print('clock columns for scalar links AB CD AD CB',A.tolist())
    # A total normal time shift is an additional one-clock restriction.
    print('one common lapse maps to',A@np.ones(4)/2)
if __name__=='__main__':
    m,n,T=vacuum();primitive();evolution(m,n,T);histories();clocks()
