"""Exact unistochastic evolution with fresh orthogonal occupied-set records."""
from local import evolve
import numpy as np,csv
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
def run(N,r,k,out):
    H,C,n,d,u=next(evolve(N,r,k,times=(0.,1.),states=True))
    i=np.arange(len(n));j=n*(n+2)-i
    a=i[i<=j];b=j[a];g=a<b;idx=np.flatnonzero(g)
    t=np.where(g,2**-.5,1.)
    def fold(rows,cols,data):
        return coo_matrix((data,(rows,cols)),shape=(len(n),len(a))).tocsr()
    plus=fold(a,np.arange(len(a)),t)+fold(b[g],idx,t[g])
    minus=(fold(a[g],idx,t[g])-fold(b[g],idx,t[g]))[:,g]
    assert np.linalg.norm(u[:,i]-u[:,j])<1e-10
    def block(P):
        M=P.T@H@P
        assert np.max(abs(H@P-P@M).sum(axis=1))<1e-10
        return eigh(M.toarray(),overwrite_a=True,check_finite=False,driver='evd')
    ep,rp=block(plus);em,rm=block(minus)
    init=(plus.T@u[0]).real
    spec=rp.T@init
    vol=n[a]+2
    V0=init**2@vol
    ref=np.bincount(n,weights=abs(u[-1])**2)
    def trans(e,R,m):
        z=e/m
        return ((R*np.cos(z))@R.T)**2+((R*np.sin(z))@R.T)**2
    for m in [1,2,4,8,16,32,64,128,256,512,1024]:
        state=rp@(spec*np.exp(-1j*ep/m))
        p=abs(state)**2
        first=p@vol
        if m>1:
            K=trans(ep,rp,m)
            K[np.ix_(idx,idx)]+=trans(em,rm,m)
            K[:,g]*=.5
            assert np.max(abs(K.sum(0)-1))<1e-10
            if N<20:
                e,R=eigh(H.toarray())
                M=trans(e,R,m)
                W=M[a,:]+M[b,:]*g[:,None]
                assert np.max(abs(W[:,a]-K))<1e-10
            for _ in range(m-1):p=K@p
        assert abs(p.sum()-1)<1e-8
        hist=np.bincount(n[a],weights=p)
        if m==1:assert np.max(abs(hist-ref))<1e-10
        V=p@vol
        row=[N,k,r,m,V0,first,V,V/V0,np.sqrt(p@((vol-V)**2))/V,abs(hist-ref).sum()/2,hist[-10:].sum(),-2*r*V-spec**2@ep,abs(p.sum()-1)]
        if out:out.writerow(row)
        if m in [1,2,8,1024]:print(np.round(row,7),flush=True)
if __name__=='__main__':
    run(12,.85,4,None)
    with open('cadence.csv','x',newline='') as f:
        w=csv.writer(f)
        w.writerow('N extras r m V0 first final ratio cv TV edge energy_change normerr'.split())
        for N in [66,88]:
            for r in [.99,.85]:
                run(N,r,8,w);f.flush()
