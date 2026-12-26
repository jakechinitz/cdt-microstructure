"""Finite illustrative phase preparation from the three Euclidean saddles.
This is a conditional construction, not a Lorentzian continuation.
"""
from point_cap import branch,X,np
from cap import scale
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from point_test import flat,insert,point,F
assert __debug__
eta=np.log(2)*scale
amplitude=.01
def bits(n):
    return amplitude*np.array(list(product((-1,1),repeat=n)),float)
def phi(model,r):
    c,g,H=model
    return eta*(c+r@g+.5*((r@H)*r).sum(axis=1))
def finite(model):
    c,g,H=model
    x=bits(6);y=bits(14)
    phase=phi(model,np.c_[x,np.zeros((64,14))])[:,None]+phi(model,np.c_[np.zeros((len(y),6)),y])[None,:]-eta*c+eta*(x@H[:6,6:]@y.T)
    v=np.exp(1j*phase)/np.sqrt(len(y))
    # Orthogonality across x is automatic because the seam label is retained.
    assert np.allclose(phase[0],phi(model,np.c_[np.tile(x[0],(len(y),1)),y]))
    print('64 old configurations, 16384 new, max norm-square error',max(abs(np.sum(abs(v)**2,axis=1)-1)))
    # Old wave packet, prepare, apply reverse and compare.
    psi=np.arange(64)+1j*np.cos(np.arange(64));psi/=np.linalg.norm(psi)
    state=psi[:,None]*v
    err=max(abs((v.conj()*state).sum(axis=1)-psi))
    assert err<1.e-12
    print('reverse error',err)
    dephase=np.exp(-1j*phase)*state
    defect=max(np.linalg.norm(dephase-dephase[:,np.arange(len(y))^(1<<i)]) for i in range(14))
    assert defect<1e-12
    print('max over 14 dressed flip residuals',defect)
    # Bare changes and an unprepared orthogonal excitation as controls.
    flip=np.arange(len(y))^1
    raw=np.linalg.norm(state-state[:,flip])
    bad=state*np.sign(y[:,0])
    overlap=np.linalg.norm((v.conj()*bad).sum(axis=1))
    print('one bare flip residual',raw,'reverse norm after orthogonal excitation',overlap)
    assert raw>1e-5 and overlap<1.e-12
    return v

def ordered(model):
    w=flat(3)
    V,q,fv,_=point(w)
    old=sorted(fv[0]|fv[1])
    assert len(old)==9
    x=bits(9)
    left=x[:,[old.index(v) for v in sorted(fv[0])]]
    right=x[:,[old.index(v) for v in sorted(fv[1])]]
    y=bits(14)[::32]
    z=bits(14)[::-32]
    a=np.exp(1j*phi(model,np.c_[left,y]))
    b=np.exp(1j*phi(model,np.c_[right,z]))
    print('two original placements order defect, sample',max(abs(a*b-b*a)))
    # Real nested incidence. Retain every existing value. The child seam is
    # entirely new. It therefore depends on six first-pocket signs.
    p=insert(w,w[0])
    V,q,faces,_=point(p)
    seam=faces[-1]
    inner=next(faces[i] for i,e in enumerate(p) if min(e[0],e[2])>=54 and not faces[i]&seam)
    new=sorted({V((j,k)) for j in range(54,64) for k in range(10)}-seam)
    assert len(new)==14
    ids=[new.index(v) for v in sorted(inner)]
    y=bits(14)
    # One fixed child assignment and all first-pocket signs.
    z=np.tile(bits(14)[0],(len(y),1))
    alpha=phi(model,np.c_[np.tile(left[0],(len(y),1)),y])
    delta=phi(model,np.c_[y[:,ids],z])
    state=np.exp(1j*(alpha+delta))/np.sqrt(len(y))
    def check(p):
        u=np.exp(-1j*p)*state
        return np.linalg.norm(u-u[np.arange(len(y))^(1<<(13-ids[0]))])
    print('nested: frozen first flip vs carried first flip residual, fixed child string',check(alpha),check(alpha+delta))
    assert check(alpha)>1e-6 and check(alpha+delta)<1.e-12
if __name__=='__main__':
    vs=[]
    for p,h in [([0,0],.5),(X[2,1:],.5),([1,1],.1)]:
        with redirect_stdout(StringIO()): model=branch(np.r_[p,np.log(h)])
        print('branch bare action',model[0])
        vs.append(finite(model))
        ordered(model)
    merged=sum(vs)/np.sqrt(3)
    norms=(abs(merged)**2).sum(axis=1)
    print('naive equal coherent sum, norm-square min/max over seam',norms.min(),norms.max())
    assert np.ptp(norms)>1.e-6
    overlaps=np.array([np.sum(vs[i].conj()*vs[j],axis=1) for i,j in [(0,1),(0,2),(1,2)]])
    features=np.c_[overlaps.real.T,overlaps.imag.T]
    print('centered overlap features singular values',np.linalg.svd(features-features.mean(axis=0),compute_uv=False))
    normalized=merged/np.sqrt(norms[:,None])
    print('seam-dependent normalization max norm-square error',max(abs((abs(normalized)**2).sum(axis=1)-1)))
    print('seam-dependent sum amplitude min/max ratio',abs(normalized).min()/abs(normalized).max())
    # A diagonal phase applied to a uniform preparation leaves magnitudes
    # constant. The normalized coherent sum usually requires more than that.
    assert np.ptp(abs(normalized))>1e-8
