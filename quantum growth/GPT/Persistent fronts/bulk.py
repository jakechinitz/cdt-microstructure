"""Test the microscopic counting assumption behind Continuing layers/quant.py.
An anchor holds an ordered string of identical additional units with no position record.
Build from the individual marked anchor transitions, not a supplied law for aggregate V.
"""
import numpy as np, scipy.sparse as sp,csv
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigh_tridiagonal
from math import comb
def parts(n,b):
    if b==1:
        yield (n,)
    else:
        for j in range(n+1):
            for tail in parts(n-j,b-1):
                yield (j,)+tail
def model(B,N,r):
    states=[s for n in range(N+1) for s in parts(n,B)]
    ids={s:i for i,s in enumerate(states)}
    counts=np.array([sum(s) for s in states])
    a=[];b=[];v=[]
    for i,s in enumerate(states):
        if counts[i]==N:break
        for j,k in enumerate(s):
            a.append(i)
            b.append(ids[s[:j]+(k+1,)+s[j+1:]])
            v.append((k+1)**r)
    K=sp.csr_matrix((v,(b,a)),shape=(len(states),)*2)
    sizes=np.bincount(counts)
    P=sp.csr_matrix((1/np.sqrt(sizes[counts]),(np.arange(len(states)),counts)),shape=(len(states),N+1))
    H=-(K+K.T)
    projected=P.T@H@P
    error=H@P-P@projected
    leakage=np.sqrt(np.asarray(error.multiply(error).sum(axis=0)).ravel())
    J=-projected.diagonal(-1)
    n=np.arange(N)
    if r==1:
        assert max(abs(J-np.sqrt((B+n)*(n+1))))<1.e-9 and max(leakage)<1.e-9
    elif r==0:assert max(abs(J-B*np.sqrt((n+1)/(B+n))))<1.e-9
    x=np.zeros(len(states));x[0]=1
    t=np.linspace(0,1.25,26)
    y=expm_multiply(-1j*H,x,start=0,stop=t[-1],num=len(t))
    p=abs(y)**2
    assert max(abs(p.sum(1)-1))<1e-10
    mean=p@counts
    sd=np.sqrt(np.maximum(0,p@(counts*counts)-mean**2))
    lost=1-(abs(P.T@y.T)**2).sum(0)
    print(N,r,'states',len(states),'tau=1',mean[20]+B,sd[20],lost[20],'response at n=4',J[4],leakage[4],flush=True)
    return [[B,N,r,u,B+m,s,w,k] for u,m,s,w,k in zip(t,mean,sd,lost,p[:,counts==N].sum(1))]
def separate(B,N,r,g=.05,q=0.):
    # Exact factorization at fixed per-anchor cutoff. The one-site matrix acts on gap counts.
    n=np.arange(N+1)
    e,U=eigh_tridiagonal(q*(n+1),-g*(n[1:]**r))
    t=np.arange(31)
    y=U@(U[0,:,None]*np.exp(-1j*e[:,None]*t))
    p=abs(y)**2
    assert abs(p.sum(0)-1).max()<1.e-10
    m=n@p
    sd=np.sqrt(np.maximum(0,B*((n*n)@p-m*m)))
    if r==1 and N>=256:
        w=np.sqrt(complex(4*g*g-q*q))
        expected=(2*g/w*np.sinh(w*t/2)).real**2 if abs(w)>1.e-8 else (g*t)**2
        assert max(abs(expected-m))<1e-9
    if r==0.5 and q==0:assert max(abs(m-(g*t)**2))<1.e-10
    return [[B,N,r,q,u,B*(1+l),s] for u,l,s in zip(t,m,sd)]
if __name__=='__main__':
    with open('data/bulk_results.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['anchors','max_total','power','tau','V','sd','outside_uniform','p_edge'])
        for N in [20,32]:
            for r in [0,.5,1]:w.writerows(model(4,N,r))
    with open('data/claude.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['anchors','max_local','power','q','time','V','sd'])
        for q in [0,.05,-.05,.08,.10,.12]:
            for N in [128,256]:
                for r in [0,.5,1]:
                    result=separate(20,N,r,q=q)
                    if q==0:print(result[-1],flush=True)
                    w.writerows(result)
