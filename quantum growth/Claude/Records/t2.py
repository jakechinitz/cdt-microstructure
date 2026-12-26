import numpy as np,scipy.sparse as sp,sys,time
from scipy.sparse.linalg import expm_multiply
from multiprocessing import Pool
def H(n,K,rule,r=.95):
    g=np.indices((K,)*n).reshape(n,-1);h=1/(1+(n-1)/2);N=K**n;A=sp.csr_matrix((N,N));st=[K**(n-1-a) for a in range(n)]
    for a in range(n):
        ok=g[a]<K-1
        w=(g[a]+1.) if rule=='even' else h*(g[a]+1+.5*sum(np.minimum(g[a]+1,g[b]) for b in range(n) if b!=a))
        i=np.nonzero(ok)[0];A=A+sp.csr_matrix((w[i],(i,i+st[a])),shape=(N,N))
    return (-(A+A.T)+sp.diags(-2*r*g.sum(0).astype(float))).tocsc(),g
C={}
def hist(a):
    n,rule,rec,s,T,k0,seed=a;rng=np.random.default_rng(seed);K=0;st=None;out=[]
    for t in range(T):
        mx=k0 if st is None else int(max(q.max() for q in st[0]))
        K=int(np.ceil((3.0*mx+22)/12)*12);K=min(K,260 if n==2 else 66)
        if (n,K,rule) not in C: C[n,K,rule]=H(n,K,rule)
        Hm,g=C[n,K,rule];x=np.zeros(K**n,complex)
        if st is None: x[sum(k0*K**(n-1-b) for b in range(n))]=1
        else: x[sum(st[0][b]*K**(n-1-b) for b in range(n))]=st[1]
        x=expm_multiply(-1j*s*Hm,x);p=abs(x)**2;p/=p.sum();top=p[(g.max(0)>K-4)].sum()
        i=rng.choice(len(p),p=p)
        if rec=='lines': st=(g[:,i:i+1],np.ones(1,complex))
        else:
            V=g[:,i].sum();j=np.nonzero((g.sum(0)==V)&(p>1e-13))[0];y=x[j];st=(g[:,j],y/np.linalg.norm(y))
        q=abs(st[1])**2;V=st[0].sum(0)[0];sp_=(q*sum(abs(st[0][a]-st[0][b]) for a in range(n) for b in range(a))).sum()/(n-1)
        out.append((V,sp_,top))
    return out
if __name__=='__main__':
    t0=time.time()
    for n,T,k0,M in ((2,5,8,60),(3,4,6,16)):
        for rule in ('near','even'):
            if n==3 and rule=='even': continue
            for rec in ('total','lines'):
                with Pool(2) as p: R=np.array(p.map(hist,[(n,rule,rec,.5,T,k0,s) for s in range(M)]))
                V=R[:,:,0]+n/2;print('%d lines %s, record %s: typical x %s | mean x %s | larger %.2f | split (sum gaps / sum size) %s | top %.0e  %.0fs'%(n,rule,rec,np.round(np.exp(np.log(V/(n*k0+n/2)).mean(0)),2).tolist(),np.round(V.mean(0)/(n*k0+n/2),2).tolist(),(V[:,-1]>n*k0+n/2).mean(),np.round(R[:,:,1].sum(0)/R[:,:,0].sum(0),2).tolist(),R[:,:,2].mean(),time.time()-t0),flush=True)
