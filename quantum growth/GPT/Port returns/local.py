"""Local two-direction split on the previous pair. Use a separate implementation of the Chebyshev action."""
import numpy as np, csv
from scipy.special import jv
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import expm_multiply
from itertools import product
def formula(k,l):
    return sum((j<=l)*.5 for j in range(1,k+2))
def checks():
    for k,l in product(range(16),repeat=2):
        # Count at each end of each port, half a unit of strength per possible trigger.
        for a,b in [(k,l),(l,k)]:
            add=sum(.5 for r in range(1,b+1) if r<=a+1)
            assert add==formula(a,b)==.5*min(a+1,b)
            if a>0:
                remove=sum(.5 for r in range(1,a+1) if r<=b)
                assert remove==formula(a-1,b)
        d=formula(k,l)+formula(l,k)+.5*min(k,l)*2
        assert d==2*min(k,l)+.5*(k!=l)
        assert k+l-d==abs(k-l)-.5*(k!=l)
def solve(N,start,law,obs,bins):
    n,l=np.tril_indices(N+1);k=n-l
    V=n+2
    i0=np.where(n<N)[0]
    i=np.tile(i0,2)
    j=np.r_[i0+n[i0]+1,i0+n[i0]+2]
    u=np.r_[k[i0],l[i0]];v=np.r_[l[i0],k[i0]]
    if law=='split': z=.5*np.minimum(1+u,v)
    elif law=='prior': z=(1+u)*(u<v)
    else: z=.5*(1+u)
    w=(2/3)*(1+u+z)
    A=coo_matrix((w,(i,j)),shape=(len(n),)*2).tocsr();A=A+A.T
    D=2*(1+n)
    if law=='split':D=D-(2/3)*(1+abs(k-l)-.5*(k!=l))
    if law=='prior':D=D-(2/3)*np.maximum(1,abs(k-l))
    assert np.allclose((A@np.ones(len(n)))[i0],D[i0])
    q=-1.98
    H=-A+diags(q*V)
    c=.5*(min(q*V-D)+max(q*V+D))
    s=1.002*max(abs(q*V-c)+D)
    M=(H-diags(np.full(len(n),c)))/s
    t=np.arange(.5,3.01 if start else 5.01,.5)
    order=int(t[-1]*s+15*np.cbrt(t[-1]*s)+36)
    z=np.arange(order+1)
    cf=(2*(1j**(-z))*jv(z[:,None],s*t).T)
    cf[:,0]*=.5
    a=(k==start)*(l==0)*1.
    init=a.copy();b=M@a
    U=np.empty((len(t),len(a)),complex)
    U[:]=cf[:,0,None]*a+cf[:,1,None]*b
    for p in range(2,order+1):
        a,b=b,2*(M@b)-a
        dest=U.imag if p%2 else U.real
        coef=cf[:,p].imag if p%2 else cf[:,p].real
        for idx in np.flatnonzero(abs(coef)>1e-17):dest[idx]+=coef[idx]*b
    if N<60:
        ref=expm_multiply((-1j*t[-1])*H,init)
        assert max(abs(ref-U[-1]*np.exp(-1j*t[-1]*c)))<1e-10
        return
    P=abs(U)**2
    energy=abs(np.sum(U.conj()*(H@U.T).T,axis=1)-init@(H@init))
    err=abs(P.sum(1)-1)
    assert max(energy)<1e-8 and max(err)<1e-9
    rows=np.column_stack([t,P@V,P@k,P@l,P@abs(k-l)/(P@V),P[:,l>=k].sum(1),P[:,n>N-10].sum(1),err,energy])
    for r in rows:obs.writerow([N,start,law,*r])
    for vol in range(4,61):
        loc=V==vol
        mass=P[-1,loc].sum()
        bins.writerow([N,start,law,t[-1],vol,mass,(P[-1,loc]@abs(k[loc]-l[loc]))/vol/mass])
    print(N,start,law,rows[-1],flush=True)
if __name__=='__main__':
    checks();solve(26,6,'split',None,None)
    with open('growth.csv','x',newline='') as f, open('sizes.csv','x',newline='') as g:
        obs,bins=csv.writer(f),csv.writer(g)
        obs.writerow('N start law gt V first second gap level_or_ahead edge norm_error energy_error'.split())
        bins.writerow('N start law gt V mass gap'.split())
        for N in [210,360]:
            for law in ['split','prior']:
                for start in (6,0):
                    if law=='prior' and N==210:continue
                    solve(N,start,law,obs,bins)
                    f.flush();g.flush()
