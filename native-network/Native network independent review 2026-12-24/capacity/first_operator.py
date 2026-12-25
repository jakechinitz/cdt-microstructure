"""Primitive and virtual bonds, then a port-exclusion Hamiltonian on seven matchings.
Virtual modes and the primitive SU(2) slots are tested in separate descriptions.
"""
from itertools import product,permutations
from math import sqrt
from exact_pair import group
import sympy as sp
import numpy as np
from scipy.linalg import expm,eigvalsh
def primitive():
    # Independently unpolarized inputs and no relative spin frame.
    # Average conjugation on second irreducible spin factor = trace on that factor times I/4.
    from math import comb
    p=np.zeros((16,16))
    for a,b,c,d in product(range(4),repeat=4):
        if a+b==c+d:p[4*a+b,4*c+d]=sqrt(comb(3,a)*comb(3,b)*comb(3,c)*comb(3,d))/comb(6,a+b)
    assert np.allclose(p@p,p)
    part=np.trace(p.reshape(4,4,4,4),axis1=1,axis2=3)
    assert np.allclose(np.kron(part,np.eye(4)/4),np.eye(16)*7/16)
    rank=0;tr=0
    for k in range(13):
        P,Q,*_=group(k);z=Q[0]*P[0]
        rank+=z.to_DM().rank();tr+=z.trace()
    print('P3 rank',round(np.trace(p)),'unpolarized weight',np.trace(p)/16,'twirled diagonal',part[0,0]/4)
    print('fixed slots bright-only re-pair rank',rank,'over 49, mean squared overlap',tr/49)
    assert rank==28 and tr/49==sp.Rational(3743,14000)
def ann(i):
    a=np.zeros((16,16))
    for x in range(16):
        if x>>i&1:a[x^(1<<i),x]=(-1)**((x&((1<<i)-1)).bit_count())
    return a
def ket(i):return np.eye(16)[:,i]
def check():
    # 0,1 are A,C. 2,3 are B,D.
    a=[ann(i) for i in range(4)];n=[u.T@u for u in a];N=sum(n);I=np.eye(16)
    X=a[0].T@a[2]+a[2].T@a[0]
    h=(n[0]+n[2]-I)@(n[0]+n[2]-I)+n[0]+n[2]-2*n[0]@n[2]-X
    assert np.allclose(h,I-X)
    omega=(ket(1)+ket(4))/sqrt(2)
    assert np.allclose(h@omega,0)
    print('parent H overlap from one occupied end, samples', [round(abs(omega@expm(-1j*t*h)@ket(1))**2,9) for t in [0,.3,.79,1.57,2.1]])
    E=[(0,2),(1,3),(0,3),(1,2)]
    V={e:expm(np.pi/4*(a[j].T@a[i]-a[i].T@a[j])) for e in E for i,j in [e]}
    assert np.allclose(V[E[0]]@ket(1),omega)
    match=[(),(0,),(1,),(2,),(3,),(0,1),(2,3)]
    # Explicit sector-dependent bond transport, constructed as local even toggles.
    frame=[]
    for m in match:
        F=I.copy()
        for i in m:F=V[E[i]]@F
        frame.append(F)
    G=np.zeros((7,7));H=np.zeros((112,112))
    S=lambda i:slice(i*16,(i+1)*16)
    for i,m in enumerate(match):
        for j,k in enumerate(match):
            diff=set(k)-set(m)
            if set(m)<set(k) and len(diff)==1:
                e=diff.pop();U=V[E[e]]
                assert np.allclose(U@frame[i],frame[j])
                G[i,j]=G[j,i]=1
                H[S(j),S(i)]=U
                H[S(i),S(j)]=U.T
    assert np.allclose(H,H.T) and np.allclose(H@np.kron(np.eye(7),N),np.kron(np.eye(7),N)@H)
    u=ket(3);W=np.zeros((112,7))
    for i,F in enumerate(frame):W[S(i),i]=F@u
    assert np.allclose(W.T@W,np.eye(7))
    assert np.allclose(H@W,W@G)
    assert np.allclose(frame[5][:,3]@frame[6][:,3],0)
    v=frame[6]@frame[5].T
    Fswap=I.copy()
    for x in range(16):
        y=(x&3)|((x&4)<<1)|((x&8)>>1)
        Fswap[:,x]=ket(y)*(-1 if (x&12)==12 else 1)
    assert np.allclose(Fswap@frame[5]@u,frame[6]@u)
    print('matching order [blank, AB, CD, AD, CB, old, new]',G.astype(int))
    print('same result as fermionic right-end swap on vacuum',np.linalg.norm((v-Fswap)@frame[5]@u),'on full states difference norm',np.linalg.norm(v-Fswap))
    assert np.allclose(np.linalg.matrix_power(H,4)[S(6),S(5)],4*v)
    assert all(np.linalg.matrix_power(G,k)[6,5]==0 for k in range(4))
    for t in [.4,1.0,2.0]:
        U=expm(-1j*t*G)
        z=(2+np.cos(np.sqrt(6)*t)-3*np.cos(np.sqrt(2)*t))/6
        assert abs(z-U[6,5])<1.e-12
        assert np.allclose(expm(-1j*t*H)@W,W@U)
        print('gt',t,'swap amplitude, probability, probability not complete',z,z*z,sum(abs(U[:5,5])**2))
    # environment of four ordered routes: leading Born weight divided by (gt)^8
    for z in [0,0.5,1]:
        C=(1-z)*np.eye(4)+z*np.ones((4,4))
        print('record overlap',z,'leading swap weight coefficient',C.sum()/24**2)
    # penalty Delta for every incomplete cell: four singles cost 2, blank costs 4
    for g in [.1,.05,.02,.01]:
        B=g*G+np.diag([4,2,2,2,2,0,0])
        w=eigvalsh(B)
        eff=(w[0]-w[1])/2
        print('g/Delta',g,'half splitting signed',eff,'ratio to leading',eff/(-g**4/4))
    theta=np.pi/2
    print('20 commuting preselected bonds, all-on probability at pi/2',np.sin(theta)**40)
if __name__=='__main__':primitive();check()
