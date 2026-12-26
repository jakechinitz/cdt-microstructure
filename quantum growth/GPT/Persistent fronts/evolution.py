import numpy as np,sys,time,scipy.sparse as sp
from pathlib import Path
from scipy.linalg import eigh_tridiagonal
t=np.arange(0,3.0001,.025)
def get(d,cap):
    full={2:33,3:21,4:15}[d]
    with np.load('front%d_%d.npz'%(d,full)) as a:
        c=a['c'][:cap+1];l=c.sum()
        m=a['m'][:l]
        p=a['p'][:l+1].copy()
        p[l-c[-1]:]=p[l-c[-1]]
        e=a['e'][:p[-1]]
        adj=sp.csr_matrix((np.ones(len(e)),e,p),shape=(l,l))
    return m,adj,c
def evolve(H,m,K):
    # Krylov projection of the state from the empty past. Also monitor residual at final time.
    L=len(m)
    Q=np.empty((K,L));Q[0]=0;Q[0,0]=1
    alpha=[];beta=[]
    for i in range(K):
        v=H@Q[i]
        if i:v-=beta[-1]*Q[i-1]
        a=Q[i]@v
        v-=a*Q[i]
        b=np.linalg.norm(v)
        alpha.append(a)
        beta.append(b)
        if i+1<K:Q[i+1]=v/b
    e,u=eigh_tridiagonal(alpha,beta[:-1])
    coef=u@(np.exp(-1j*e[:,None]*t)*u[0,:,None])
    residual=abs(coef[-1]*beta[-1])
    n,B,A,C,R,I,P=m.T
    obs=np.array([n,n*n,B,B*B,A,R,I,P,n==n.max(),n==0,B==0])
    vals=[]
    for i in range(0,len(t),16):
        z=coef[:,i:i+16].T
        x=z.real@Q
        y=z.imag@Q
        p=x*x+y*y
        vals.append(np.c_[p@obs.T,p.sum(1)-1])
    values=np.vstack(vals)
    values[:,1]=np.sqrt(np.maximum(0,values[:,1]-values[:,0]**2))
    values[:,3]=np.sqrt(np.maximum(0,values[:,3]-values[:,2]**2))
    return np.c_[t,values,residual]
def run(d,cap,k,lam,stack=0,K=90):
    m,G,c=get(d,cap)
    n,B,A,C,R,I,P=m.T
    H=-(G+G.T)+sp.diags(k*(C+stack*P)+lam*n)
    E=np.asarray(G.sum(1)).ravel()
    rem=np.asarray(G.sum(0)).ravel()
    total=np.bincount(n.astype(int),weights=E)
    J=total[:-1]/np.sqrt(c[1:]*c[:-1])
    if d==3:
        assert (np.diff(G.indptr)>=0).all()
        # Every directed edge increases frontier size by 3 minus number of used predecessors
        a,b=G.nonzero()
        assert np.all((B[b]-B[a]>=0)&(B[b]-B[a]<=3))
    level=np.c_[np.arange(cap),c[:-1],total[:-1],total[:-1]/c[:-1],total[:-1]/c[1:],J,np.bincount(n.astype(int),weights=B)[:-1]/c[:-1]]
    tag='d%d_N%d_k%g_l%g_s%g_K%d'%(d,cap,k,lam,stack,K)
    z=evolve(H,m,K)
    np.savetxt(dest/(tag+'.csv'),z,delimiter=',',header='tau,n,sd_n,extra_links,sd_links,all_front,radius,interior,stacked,at_cap,empty,no_links,norm_error,residual',comments='')
    np.savetxt(dest/('levels%d_%d.csv'%(d,cap)),level,delimiter=',',header='n,states,edges,mean_adds,mean_reverse_next,J,mean_links',comments='')
    print(tag, len(c),len(m),'1,1.5,2,2.5,3',np.round(z[40::20,1],5),np.round(z[40::20,3],5),'norm residual',abs(z[:,-2:]).max(0),flush=True)
    return z
if __name__=='__main__':
    dest=Path(sys.argv[1]);dest.mkdir()
    start=time.time()
    for d,cap in [(2,33),(3,17),(3,21),(4,12),(4,15)]:
        run(d,cap,0,0)
        if d>2:run(d,cap,.0459,0)
    for k,l in [(.0768,0),(.0459,.01),(.0459,1.),(1.,0)]:
        run(3,21,k,l)
    run(4,15,.0459,0,6.15-2*.5383334974)
    run(3,21,.0459,0,K=108)
    run(4,15,.0459,0,K=108)
    print('elapsed',time.time()-start)
