import numpy as np,time
from scipy.special import jv
t0=time.time()
def evolve(n,N,K,r,t):
    nb=[[(i+1)%n,(i-1)%n] if n>2 else [1-i] for i in range(n)];h=1/(1+len(nb[0])/2);g=np.indices((N,)*n,dtype=np.float32)
    W=[]
    for i in range(n):
        a=h*(g[i]+1+.5*sum(np.minimum(g[i]+1,g[j]) for j in nb[i]));W.append(np.take(a,range(N-1),i))
    V=g.sum(0);d=-2*r*V;s=K**(1/3);x=np.exp(-((g-K)**2).sum(0)/(4*s*s)).astype(complex);x/=np.linalg.norm(x)
    # A with + sign after removing (-1)^V : H = -2rV + (C + C+)
    lo=(d-2*V-2*n).min();hi=(d+2*V+2*n).max();c=(lo+hi)/2;b=(hi-lo)/2*1.01
    sl=lambda i,a:tuple(slice(None) if j!=i else a for j in range(n))
    def H(y):
        z=(d-c)*y
        for i in range(n): z[sl(i,slice(1,None))]+=W[i]*y[sl(i,slice(0,-1))];z[sl(i,slice(0,-1))]+=W[i]*y[sl(i,slice(1,None))]
        return z/b
    z=b*t;M=int(z+12*z**(1/3)+20);a0=x;a1=H(x);o=jv(0,z)*a0-2j*jv(1,z)*a1
    for m in range(2,M+1): a0,a1=a1,2*H(a1)-a0;o+=2*(-1j)**m*jv(m,z)*a1
    return o,V
def cp(X,R,it,rng,F=None):
    n=X.ndim;N=X.shape[0]
    if F is None: F=[rng.normal(size=(N,R))+1j*rng.normal(size=(N,R)) for _ in range(n)]
    le='abcd'[:n]
    for _ in range(it):
        for i in range(n):
            G=np.ones((R,R),complex)
            for j in range(n):
                if j!=i: G*=F[j].conj().T@F[j]
            Y=X
            # contract from last axis
            first=True
            for j in range(n-1,-1,-1):
                if j==i: continue
                if first: Y=np.tensordot(Y,F[j].conj(),(j,0)) ;first=False;ax=[q for q in range(n) if q!=j]
                else:
                    p=ax.index(j);Y=np.einsum(Y,list(range(Y.ndim)),F[j].conj(),[p,Y.ndim-1],[q for q in range(Y.ndim) if q!=p]);ax.remove(j)
            F[i]=np.linalg.solve(G+1e-9*np.trace(G).real/R*np.eye(R),Y.T).T
    s=','.join(l+'z' for l in le);Z=np.einsum(s+'->'+le,*F,optimize=True);return Z,F
rng=np.random.default_rng(0)
q_=np.random.default_rng(5);Ft=[q_.normal(size=(20,3))+1j*q_.normal(size=(20,3)) for _ in range(3)];Xt=np.einsum("az,bz,cz->abc",*Ft);Zt,_=cp(Xt,3,60,rng);print("check: known sum of 3 products, overlap %.8f"%(abs(np.vdot(Zt,Xt))**2/np.linalg.norm(Zt)**2/np.linalg.norm(Xt)**2))
for n,N,Rs,it in ((2,64,(1,2,4,6,8,12),40),(3,60,(1,2,4,6,8,12,16),40),(4,38,(1,2,4,8,12,16,24),14)):
    X,V=evolve(n,N,8.,.85,1.5);p=abs(X)**2;m=(p*V).sum();sd=np.sqrt((p*V*V).sum()-m*m);rim=1-p[(slice(0,N-2),)*n].sum()
    print('%d regions: mean units a region %.2f, spread of total %.2f, norm-1 %.0e, at limit %.0e %.0fs'%(n,m/n,sd,p.sum()-1,rim,time.time()-t0),flush=True)
    for R in Rs:
        Z,F=cp(X,R,it,rng);nz=np.linalg.norm(Z);ov=abs(np.vdot(Z,X)/nz)**2;q=abs(Z/nz)**2;a=(q*V).sum();s2=np.sqrt((q*V*V).sum()-a*a);ok=ov>.99 and abs(s2/sd-1)<.05
        print('   M %2d overlap %.4f spread error %+.1f%% %s %.0fs'%(R,ov,100*(s2/sd-1),'PASS' if ok else '',time.time()-t0),flush=True)
        if ok and ov>.995: break
