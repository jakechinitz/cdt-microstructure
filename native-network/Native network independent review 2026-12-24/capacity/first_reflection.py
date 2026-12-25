"""Do the normalized formation amplitudes give a clean exchange?
An explicit seven matching test with virtual fermionic frames and a controlled phase.
"""
import numpy as np
from scipy.linalg import expm,block_diag
from first_operator import ann,ket
from math import sqrt,pi
def run():
    edges=[(0,2),(1,3),(0,3),(1,2)]
    sets=[(),(0,),(1,),(2,),(3,),(0,1),(2,3)]
    complete=[{0,1},{2,3}]
    # H = g(C+C^dagger), g=1
    H=np.zeros((7,7))
    d=[sum(set(s)<=c for c in complete) for s in sets]
    src=np.zeros(7);src[0]=1
    for i,s in enumerate(sets):
        for j,t in enumerate(sets):
            if set(s)<set(t) and len(t)==len(s)+1:
                H[i,j]=H[j,i]=sqrt(d[j]/d[i])
    t=pi/2
    U=expm(-1j*t*H)
    assert np.allclose(U[:,0],[0]*5+[-1/sqrt(2)]*2)
    for x in [.23,.85,pi/2,pi]:
        A=expm(-1j*x*H)[6,5]
        assert abs(A-(np.cos(x)**2-np.cos(sqrt(2)*x))/2)<1.e-12
    print('d',d,'one pulse at pi/2: old to new probability, total partial weight',abs(U[6,5])**2,sum(abs(U[:5,5])**2))
    V=[]
    for i,j in edges:
        a,b=ann(i),ann(j)
        V.append(expm(pi/4*(b.T@a-a.T@b)))
    Dlist=[]
    for s in sets:
        F=np.eye(16)
        for i in s:F=V[i]@F
        Dlist.append(F)
    D=block_diag(*Dlist)
    # check the full implementation against the local even interaction
    K=D@np.kron(H,np.eye(16))@D.T
    S=lambda j:slice(16*j,16*j+16)
    for i,s in enumerate(sets):
        for j,l in enumerate(sets):
            if H[i,j] and i<j:
                k,=set(l)-set(s)
                assert np.allclose(K[S(j),S(i)],H[i,j]*V[k])
    W=expm(-1j*t*K)
    print('one pulse maps blank virtual reference to two possible Q.11 matchings',
          np.linalg.norm(W[:,3]+(D[:,5*16+3]+D[:,6*16+3])/sqrt(2)))
    for phi in (0,pi/3,pi/2,pi):
        R=np.eye(112,dtype=complex);R[:16,:16]*=np.exp(1j*phi)
        T=W@R@W.conj().T
        assert np.linalg.norm(T.conj().T@T-np.eye(112))<1e-12
        assert np.linalg.norm(T[:80,80:])<1.e-12
        v=(np.exp(1j*phi)-1)/2
        assert np.allclose(T[S(6),S(5)],v*Dlist[6]@Dlist[5].T)
        print('phase/pi',phi/pi,'swap P',abs(v)**2,'leakage norm',np.linalg.norm(T[:80,80:]),'reverse error',np.linalg.norm(T.conj().T@T-np.eye(112)))
    assert np.allclose(T@D[:,5*16+3],-D[:,6*16+3])
    assert np.allclose(T@T,np.eye(112))
    # Physical fermionic permutation vs a passive frame change.
    F=np.eye(16)
    for x in range(16):
        y=(x&12)|((x&1)<<1)|((x&2)>>1)
        F[:,x]=ket(y)*(-1 if (x&3)==3 else 1)
    assert np.allclose(F@ket(3),-ket(3))
    R=np.eye(112);R[:16,:16]=F
    Y=W@R@W.conj().T
    assert np.allclose(Y@D[:,5*16+3],-D[:,6*16+3])
    print('controlled fermionic permutation: vacuum transfer error',np.linalg.norm(Y@D[:,5*16+3]+D[:,6*16+3]),'difference on whole register',np.linalg.norm(T-Y))
    # No such extra exchange: path products from different activation orders agree.
    K1=V[3]@V[2]@V[1].T@V[0].T
    K2=V[2]@V[3]@V[0].T@V[1].T
    print('ordinary reversed path ordering difference',np.linalg.norm(K1-K2))
    assert np.allclose(K1,K2)
    # perfect subspace basis sorted old, new. Distinguishable routes halve success of pi reflection.
    for q in [0,.5,1]:
        # branch decomposition in two eigenchannels, final history overlap q 
        print('eigenchannel record overlap',q,'pi-reflection observed exchange',(1+q)/2)
if __name__=='__main__':run()
