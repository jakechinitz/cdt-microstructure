import sys,csv,numpy as np
from signal_mesh import mesh,bfs
from signal_paths import unit
from scipy.sparse import coo_matrix,csr_matrix,diags,eye
from scipy.sparse.linalg import eigsh
from time import perf_counter
def wave(G,off,P,full,seed):
    n=len(G);N=len(off)-1
    rng=np.random.default_rng(34521+seed)
    S=rng.choice(n,900,replace=False)
    D,h=bfs(G,S[:14],S[14:]);mean=h@np.arange(len(h))/h.sum()
    if full:
        L=4*eye(n,format='csr')-csr_matrix((np.ones(4*n),G.ravel(),np.arange(n+1)*4),shape=(n,n))
        I=S
    else:
        x,y,z=P
        A=coo_matrix((z.astype(float),(x,y)),shape=(N,N)).tocsr()
        B=A+A.T;w=np.diff(off)
        assert np.all(B.sum(1).A.ravel()==w)
        sq=diags(1/np.sqrt(w))
        L=eye(N,format='csr')-sq@B@sq
        I=np.searchsorted(off,S,side='right')-1
    start=perf_counter()
    e,Q=eigsh(L,k=15,which='SA',tol=2.e-6,ncv=37,v0=rng.normal(size=len(L.indptr)-1))
    err=np.max(np.linalg.norm(L@Q-Q*e,axis=0))
    assert abs(e[0])<1e-7 and e[1]>0 and err<1e-5
    a=e[1:5];b=e[5:14]
    # Scalar normal mode embedding. No distances used to choose the eigenvectors.
    pts=unit(Q[I,1:5])
    pred=np.arccos(np.clip(pts[:14]@pts[14:].T,-1,1))/np.pi
    pair=np.sqrt(np.mean((D/(2*mean)-pred)**2))
    return [n,N,mean,a.mean(),a.std()/a.mean(),b.mean()/a.mean(),b.std()/b.mean(),e[5]/e[4],e[14]/e[13],mean**2*a.mean(),pair,err,perf_counter()-start,*e]
if __name__=='__main__':
    with open(sys.argv[1],'x',newline='') as f:
        w=csv.writer(f);w.writerow('kind m seed t full N parent mean gap cv ratio cv2 gap1 gap2 product pair residual seconds'.split()+[f'e{j}' for j in range(15)])
        for m in (9,13,19,27,37):
            for seed in (31,32,33,0):
                t=m//2
                G,off,N,P=mesh(m,seed,t,seed==0)
                for full in ([False,True] if m<=13 or (m==19 and seed==31) else [False]):
                    r=wave(G,off,P,full,seed)
                    w.writerow(['bit' if seed else 'ordered',m,seed,t,int(full),*r]);f.flush()
                    print(m,seed,full,np.round(r[4:13],4),flush=True)
                del G
