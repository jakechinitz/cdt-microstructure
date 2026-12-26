"""Read-only tests of H.9, H.10-11, H.15 and Q.9, Q.11a. Run python -B vertex_geometry.py."""
from pathlib import Path
from itertools import combinations, product
from math import exp, log, fsum, sqrt, sin, cos
import numpy as np
import json

assert __debug__
HERE=Path(__file__).resolve().parent
data=HERE.parents[1]/"Matter sector/chain_clock_2026-10-13/orbital_transfer_2026-10-16"
I=np.eye
dag=lambda a:a.conj().T
norm=np.linalg.norm
def check(a,b,tol=2.e-12):
    np.testing.assert_allclose(a,b,atol=tol,rtol=0)

def step(h,t):
    e,v=np.linalg.eigh(h)
    return (v*np.exp(-1j*t*e))@dag(v)

def response():
    # H.9 hard core n_d=0 or 1. All occupation patterns and all 9 one-mark labels.
    eta=.029866844393522614
    weights=[exp(-eta*(48-(sum(s)**2-sum(i*i for i in s))/3)) for s in combinations(range(-3,4),4)]
    p=[w/fsum(weights)/48 for w in weights]
    g=-48*fsum(x*log(x) for x in p)
    B=sqrt(eta)*np.array([[2/7,2/7]])
    alpha=sqrt(1-(B@B.T).item())
    U=np.block([[I(2)-B.T@B/(1+alpha),-B.T],[B,np.array([[alpha]])]])
    check(dag(U)@U,I(3))
    # Disjoint strands: evaluate the joint scalar return matrix element
    # as the product of its 21 components. No truncation of this contraction.
    edges=list(combinations(range(7),2))
    count=0
    for n in product((0,1),repeat=7):
        for label in range(10):
            d=int(label!=0)
            a=exp(-g*d)
            for i,j in edges:
                a*=(U if d*n[i]*n[j] else I(3))[2,2]
            check(a,exp(-g*d)*alpha**(d*sum(n)*(sum(n)-1)//2),1e-16)
            count+=1
    zeta=9*a
    check(zeta,.005123584484947,1e-15)
    print('H.9 branches, eta, entropy, alpha, zeta',count,eta,g,alpha,zeta)
    return zeta

def history():
    # A controlled move acting on TWO labels from an old register.
    # History basis populations always survive. Can history alone recover phase?
    plus=np.array([1.,1.])/sqrt(2)
    minus=np.array([1.,-1.])/sqrt(2)
    for theta in [0.,np.pi/6,np.pi/2]:
        V=np.column_stack((np.kron([1.,0.],[1.,0.]),np.kron([0.,1.],[cos(theta),sin(theta)])))
        check(V.T@V,I(2))
        def hist(v):
            a=(V@v).reshape(2,2)
            return a@a.T
        for e in I(2):check(hist(e),np.outer(e,e))
        phase_distance=sum(abs(np.linalg.eigvalsh(hist(plus)-hist(minus))))/2
        birth=sin(theta)**2
        check(phase_distance**2+birth,1)
        print('Old-label controlled move: probability for label 1, history +/- trace distance',round(birth,10),round(phase_distance,10))

def reset_and_frame():
    # Two normalized wedge matchings in four modes, fixed-size graph control.
    def pair(L,R):
        v=np.zeros(16)
        for i,j in product(L,R):
            v[2**i+2**j]+=(1 if i<j else -1)*.5
        return v
    vac=[pair((0,2),(1,3)),pair((0,3),(1,2))]
    check(vac[0]@vac[1],0)
    ref=I(16)[:,3]
    def unit(x):
        v=ref-x
        return I(16)-2*np.outer(v,v)/(v@v)
    W=list(map(unit,vac))
    J=np.column_stack([np.kron(I(2)[i],x) for i,x in enumerate(vac)])
    # Export a reference-frame state. Raw export gives zero coherence.
    check((W[0].T@vac[0])@(W[1].T@vac[1]),1)
    for angle in [0.,np.pi/6,np.pi/2]:
        L=step(np.array([[0.,1.],[1.,0.]]),angle)
        D=np.kron(np.diag([1,0]),W[0])+np.kron(np.diag([0,1]),W[1])
        check(D@np.kron(L,I(16))@D.T@J,J@L)
        print('Same Q.11a connection: second matching probability',round(abs(L[1,0])**2,10))
    # Full matrix-unit check, not just classical diagonals. R is a small
    # test register. Mixed reset modeled by a purification in the output.
    S=4  # geometry times a retained two-state mark
    fresh=np.sqrt([.2,.8])
    psi=np.diag(fresh).ravel()
    U=step(np.array([[0.,0.,.3,0.],[0.,1.,0.,.8],[.3,0.,.1,0.],[0.,.8,0.,.5]]),.7)
    # axes S_out, fresh, purifier, old history, (S_in, old)
    V=np.column_stack([np.kron(U[:,s],np.kron(psi,I(2)[:,a])) for s,a in product(range(S),range(2))])
    check(dag(V)@V,I(S*2))
    for i,j in product(range(S*2),repeat=2):
        s,a=divmod(i,2)
        t,b=divmod(j,2)
        out=np.outer(V[:,i],V[:,j].conj()).reshape(S,2,2,2,S,2,2,2)
        check(np.einsum('ifphjgph->ifjg',out).reshape(8,8),
              int(a==b)*np.kron(np.outer(U[:,s],U[:,t].conj()),np.diag(fresh**2)))
        check(np.einsum('ifpaifpb->ab',out),int(s==t)*np.outer(I(2)[a],I(2)[b]))
    print('Retained coupled dynamics, complete reset and exact export: 64 input matrix units PASS')

def orbital(zeta):
    meta=json.loads((data/'joint_orbital_clock_results.json').read_text(encoding='utf8'))
    with np.load(data/'joint_orbital_clock_matrices.npz',allow_pickle=False) as a:
        G,H,R,D0,D1=[a[k] for k in ['geometry','orbital','interpolation','old_dirac','new_dirac']]
    n=len(D0)
    m=.23
    assert (n,len(D1))==(30,44)
    # Independently reconstruct H.15 from the Dirac data and the stored R.
    check(G,meta['geometry_generator'])
    check(dag(R)@R,I(n))
    def omega(D):
        d,v=np.linalg.eigh(D)
        return (v*np.sqrt(d*d+m*m))@dag(v)
    check(H,np.block([[omega(D0)+G[0,0]*I(n),G[0,1]*dag(R)],
                      [G[1,0]*R,omega(D1)+G[1,1]*I(len(D1))]]))
    delta=meta['selected_reference_interval_in_ticks']
    A=np.array([[.1169508311,.3422031803],[.3422031803,1.]])
    e,v=np.linalg.eigh(G)
    K=(v*np.exp(-delta*e))@dag(v)
    check(A.T@A,K,1.e-9)
    # Multiplication of an ENTIRE Euclidean block by one scalar shifts
    # the corresponding generator by an identity. Distinct sectors may differ.
    Hdec=G-log(zeta)/delta*I(2)
    t=.17
    U=step(H,t)
    L=step(G,t)
    check(step(Hdec,t),np.exp(1j*t*log(zeta)/delta)*L)
    p=abs(L[1,0])**2
    pkt=norm(U[n:,0])**2
    check(pkt,meta['probability_changed_geometry'])
    d,v=np.linalg.eigh(D0)
    zero=v[:,abs(d)<1.e-9]
    assert zero.shape==(30,2)
    check(D1@R@zero,0)
    rest=np.block([[zero,np.zeros_like(zero)],[np.zeros_like(R@zero),R@zero]])
    check(H@rest,rest@np.kron(G+m*I(2),I(2)))
    check(U@rest,np.exp(-1j*t*m)*rest@np.kron(L,I(2)))
    print('H.15 geometry off-diagonal, leading probability coefficient',G[1,0],abs(G[1,0])**2)
    print('t=.17 vacuum, rest, basis packet',p,norm(U[n:,:n]@zero[:,0])**2,pkt)
    print('t=.17 range over starting normalized smaller orbitals',np.linalg.eigvalsh(dag(U[n:,:n])@U[n:,:n])[[0,-1]].tolist())
    print('harmonic transport error',norm(H@rest-rest@np.kron(G+m*I(2),I(2))))
    # Hold the within-geometry excitation terms fixed and turn off hopping.
    nohop=H.copy()
    nohop[:n,n:]=0
    nohop[n:,:n]=0
    check(step(nohop,t)[n:,:n],0)
    # Reverse motion from vectors orthogonal to the image of R.
    Q=np.linalg.svd(R,full_matrices=True)[0][:,n:]
    check(H[:n,n:]@Q,0)
    sv=np.linalg.svd((H@H)[:n,n:]@Q,compute_uv=False)
    assert len(sv)==14 and min(sv)>.1
    print('Reverse: 14 missing linear amplitudes, t^4 probability coefficient range',np.min(sv**2/4),np.max(sv**2/4))
    print('No-geometry-hopping control: zero. Common scalar and harmonic mass invariance PASS')

def pockets():
    # Compare active counts along the actual nested seam with a possible
    # enlarged system including complete, disconnected spare spheres.
    from renew import flat,insert,color
    from geometry import pocket
    from transition import G as port_transport
    def sites(web):
        return len({v for a,r,b,s,f in web for v in (a,b)})
    w=flat()
    for i in range(2):
        a=w[0] if i==0 else w[-1]
        nxt=insert(w,a)
        old=set(w)
        spare=set(pocket(len(w)//2))
        new=set(nxt)
        assert old-new=={a} and len(new-old)==21
        assert len((old|spare)-new)==len(new-(old|spare))==2
        assert len(spare)==20
        before=(old|spare)-new
        after=new-(old|spare)
        def ends(z):
            return {(a,r) for a,r,b,s,f in z}|{(b,s) for a,r,b,s,f in z}
        assert ends(before)==ends(after) and len(ends(before))==4
        assert sorted(map(port_transport,before))==sorted(map(port_transport,after))
        assert sites(old)+10==sites(new)==sites(old|spare)
        assert len(color(nxt)[2])==len(nxt)
        print('Native seam',sites(old),'to',sites(new),'deleted / added bonds',len(old-new),len(new-old),
              'with disconnected spare',len((old|spare)-new),len(new-(old|spare)))
        w=nxt

if __name__=='__main__':
    zeta=response()
    history()
    reset_and_frame()
    orbital(zeta)
    pockets()
