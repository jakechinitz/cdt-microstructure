"""Exhaust the invariant binary tests, then check a local reversible evolution."""
from itertools import product
import numpy as np
import csv

def support(m):
    # A virtual number-preserving hop between two incoming local ports
    # is possible. Magnitude is independent of fermionic ordering.
    b=np.array(list(product((0,1),repeat=m)))
    P=np.zeros((2**m,2**m))
    for i in range(m):
        for j in range(m):
            if i==j: continue
            F=np.zeros_like(P)
            for k,v in enumerate(b):
                if v[i] or not v[j]: continue
                w=v.copy(); w[i]=1;w[j]=0
                parity=v[min(i,j)+1:max(i,j)].sum()
                F[np.flatnonzero((b==w).all(1))[0],k]=(-1.)**parity
            P+=F.T@F
    N=b.sum(1)
    assert np.all(np.diag(P)==N*(m-N))
    return (np.diag(P)>0).astype(float)
def inspect():
    # admissible at m=2 implies admissible after adding an input.
    # occupation inversion applies simultaneously to all incoming ports
    results=[]
    for bits in product((0,1),repeat=8):
        f=lambda m,n:bits[sum(j//2+1 for j in range(1,m))+min(n,m-n)]
        if any(f(m,0) for m in range(1,5)) or f(2,1)!=1: continue
        if any(f(m,n)>min(f(m+1,n),f(m+1,n+1)) for m in range(1,4) for n in range(m+1)): continue
        results.append(bits)
    print('gates after stated assumptions',results)
    assert len(results)==1
    for m in range(1,5):
        p=support(m)
        assert all(p[i]==fval(results[0],m,i.bit_count()) for i in range(len(p)))
        assert p.mean()==1-2.**(1-m)
        print('m',m,'p',p.mean())
def fval(bits,m,n):
    return bits[sum(j//2+1 for j in range(1,m))+min(n,m-n)]
def star():
    # Occupation bits of local half-ports, partners carry complements.
    # In this one-copy sector the vacuum is uniform.
    om=np.ones(8)/np.sqrt(8)
    A,B=np.repeat(support(2),2),support(3)
    p=np.array([A.mean(),B.mean()])
    assert np.allclose(p,[.5,.75])
    print('record overlap', (A@B)/np.sqrt((A@A)*(B@B)))
    H=np.zeros((24,24))
    for i,a in enumerate((A,B),1): H[:8,8*i:8*i+8]=np.diag(a)
    H+=H.T
    V=np.kron(np.eye(3),om[:,None])
    K=V.T@H@V
    assert np.allclose(K[0,1:],p)
    print('projected H',K)
    # Return the same wavefunction at negative time.
    t=np.linspace(0,2*np.pi,801)
    for name,G in [('raw',H),('closed',V@K@V.T)]:
        e,u=np.linalg.eigh(G)
        v=u@((u.T@V[:,0])[:,None]*np.exp(-1j*e[:,None]*t))
        z=V.T@v
        leak=1-np.sum(abs(z)**2,axis=0)
        err=np.max(np.abs(u@((u.T@v)*np.exp(1j*e[:,None]*t))-V[:,0,None]))
        print(name,'max leakage',max(leak),'reversal error',err)
        assert err<1e-12
        if name=='closed': assert np.max(abs(leak))<1e-12
        else: assert max(leak)>.1
        for j in range(0,len(t),10):
            yield [name,t[j],*np.sum(abs(v[:,j].reshape(3,8))**2,axis=1),*abs(z[:,j])**2,leak[j],err]
if __name__=='__main__':
    inspect()
    rows=list(star())
    with open('contact.csv','x',newline='') as f:
        w=csv.writer(f)
        w.writerow('rule t start tip gap ref_start ref_tip ref_gap outside_reference max_reverse_error'.split())
        w.writerows(rows)
