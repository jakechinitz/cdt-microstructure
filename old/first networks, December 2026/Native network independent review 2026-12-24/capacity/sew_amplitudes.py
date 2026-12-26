"""Distinguish a symmetric Euclidean history sum from a real time
contraction for a single observed outcome. Two explicit finite controls."""
from point_join import bits,eta,branch,X,np,redirect_stdout,StringIO,phi
from sew_spacetime import caps
assert __debug__
def transfer():
    # Fixed illustrative histories with product height H=1 on either side,
    # no volume term or unmarked automorphism factors.
    S=np.array([r[1] for r in caps()])-np.sqrt(6)
    w=np.exp(eta*S)
    print('sewn excesses relative to geometric mean of diagonal histories',S)
    print('Euclidean ratios',w,'sum',sum(w))
    z=np.exp(4*eta)
    for name,q in zip(['A','B','C','ABC'],[*w,sum(w)]):
        T=np.array([[1.,q*z],[q*z,z*z]])
        ev,V=np.linalg.eigh(T)
        assert ev[0]<0<ev[1]
        # Model only: reconstruct from the positive two-step transfer.
        H=(V*-np.log(abs(ev)))@V.T
        U=(V*np.exp(1j*np.log(abs(ev))))@V.T
        assert np.max(abs(U.conj().T@U-np.eye(2)))<1e-12
        assert np.max(abs((V*ev**2)@V.T-T.T@T))<1e-10
        print(name,'one-step eigenvalues',ev,'two-step eigenvalues',ev**2,
              'test unit-time transition |U10|^2',abs(U[1,0])**2,'generator off diagonal',H[0,1])
    print('required product diagonal boost for nonnegative determinant',sum(w)**2)
def maps():
    x=bits(6);y=bits(14)
    for p,h in [([0,0],.5),(X[2,1:],.5),([1,1],.1)]:
        with redirect_stdout(StringIO()): model=branch(np.r_[p,np.log(h)])
        _,_,H=model
        phase=phi(model,np.c_[x,np.zeros((64,14))])[:,None]+phi(model,np.c_[np.zeros((len(y),6)),y])[None,:]-eta*model[0]+eta*x@H[:6,6:]@y.T
        yield np.exp(1j*phase)/np.sqrt(len(y))
def apply(v,f,p,reverse=False):
    # The 64 original face settings are retained, hence disjoint output blocks.
    # v carries a conditional vector in the occupied sector per setting.
    n=(abs(v)**2).sum(axis=1)
    assert n.max()<=1+1.e-12
    a=np.sqrt(np.maximum(1-n,0))
    b=(v.conj()*p).sum(axis=1)
    s=-1 if reverse else 1
    return a*f-s*b,p+v*(s*f-b/(1+a))[:,None]
def norm(f,p):return np.linalg.norm(f)**2+np.linalg.norm(p)**2
def check(v):
    n=(abs(v)**2).sum(axis=1)
    print('birth weight range',n.min(),n.max(),'max norm if treated as forced join',np.sqrt(n.max()))
    f=np.arange(1,65)+1j*np.sin(np.arange(64));f/=np.linalg.norm(f)
    p=np.exp(1j*np.arange(v.size).reshape(v.shape)*.087)/np.sqrt(v.size)
    for a,b in [(f,0*p),(f/np.sqrt(2),p/np.sqrt(2))]:
        y,z=apply(v,a,b)
        c,d=apply(v,y,z,True)
        e=np.sqrt(norm(c-a,d-b))
        assert abs(norm(y,z)-1)<1e-12 and e<1e-12
        print('output norm squared',norm(y,z),'adjoint return error',e)
    # Orthogonal data stay in the pocket sector.
    proj=(v.conj()*p).sum(axis=1)/n
    dark=p-proj[:,None]*v
    out=apply(v,0*f,dark)
    assert np.sqrt(norm(out[0],out[1]-dark))<1e-12
def real_time():
    V=list(maps())
    # Phases, probe sizes and coefficients are controls. Same three geometric
    # branches, distinct completions, no separate normalization per output.
    print('equal 1/3 coherent coefficients')
    check(sum(V)/3)
    print('same strength, branch C opposite phase')
    check((V[0]+V[1]-V[2])/3)
    print('orthogonal records, same coefficients: total joined weight',3/9)
    print('equal 1/sqrt(3) coefficients would require max birth weight',np.max((abs(sum(V))**2).sum(axis=1)/3))
if __name__=='__main__':
    transfer()
    real_time()
