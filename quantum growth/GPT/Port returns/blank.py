"""Use an unwritten history flag before its ordinary export. Dense check, common-frame A."""
import numpy as np,csv
from scipy.linalg import expm,norm
def trial():
    # Four-mode local Fock basis. A 105-state residual is acted on identically.
    I=np.eye(16)
    signs=lambda j:np.diag([1-2*((a>>j)&1) for a in range(16)])
    # (x,y) share an opening, x alone has an exposed opportunity.
    # Geometry states on the blank sector, two orthogonal temporary records.
    # Input x also has a second matched opening to z to check noncommutation.
    # Total auxiliary register represented in direct-sum form.
    M=np.array([[1,1,0],[1,0,1],[0,0,1]],float)
    d=48
    W=np.concatenate([np.kron(M[:,j:j+1].T,signs(j)) for j in range(3)])
    G=np.zeros((2*d,2*d),complex);G[d:,:d]=W
    X=G+G.T.conj();Y=1j*(G-G.T.conj())
    K=np.kron(M@M.T,I)
    assert np.allclose(W.T@W,K)
    t=.4
    target=expm(1j*t*K)
    for n in [1,4,16,64,256,1024,4096]:
        s=np.sqrt(t/(2*n))
        U=expm(-1j*s*Y); V=expm(-1j*s*X)
        C=U@V@U.conj().T@V.conj().T
        # echo cancels third-order open-block error
        D=U.conj().T@V.conj().T@U@V
        for label,T in [('plain',np.linalg.matrix_power(C,n)),('echo',np.linalg.matrix_power(D@C,n//2) if n>1 else None)]:
            if T is None:continue
            yield label,n,norm(T[:d,:d]-target,2),norm(T[d:,:d],2)**2,norm(T.conj().T@T-np.eye(2*d),2)
def closed():
    # One exposed port. A is arbitrary, no opposite spatial endpoint is present.
    # Full excursion time for the off-resonant two-state block.
    Z=np.diag([1.,-1.]);I=np.eye(2)
    for gap in [2,32,512,8192]:
        lam=np.sqrt(gap)
        H=np.block([[0*I,lam*Z],[lam*Z,gap*I]])
        T=2*np.pi/np.sqrt(gap**2+4*gap)
        R=expm(-1j*T*H)
        shift=-2*gap/(gap+np.sqrt(gap**2+4*gap))
        assert np.allclose(R[:,:2],np.eye(4)[:,:2]*np.exp(-1j*T*shift),atol=1e-12,rtol=0)
        print('exposed only',gap,shift,norm(R[2:,:2],2))
closed()
with open('blank.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow(['word','cycles','max_error_on_blank_block','worst_leak_probability','unitarity_error'])
    for r in trial():w.writerow(r);print(*r)
