"""Is the near-return explained by a few eigenstates? Energies relative to the bare diagonal."""
import csv,numpy as np
from scipy.sparse import load_npz,diags
from scipy.sparse.linalg import eigsh
def fit(tag,N,q,w,vec):
    data=np.load(tag+'.npz')
    K=data['levels'][:N+1].sum()
    n=data['n'][:K];X=data['X'][:K];B=X.shape[1]
    A=load_npz(tag+'_A.npz')[:K,:K].tocsr()
    H=diags(q*n)-A
    s=np.zeros(K);s[0]=1
    e,F=eigsh(H,k=6,v0=s,which='LA',tol=1.e-11)
    order=np.argsort(-e);e=e[order];F=F[:,order]
    res=np.linalg.norm(H@F-F*e,axis=0)
    assert max(res)<1.e-8
    p=F[0]**2
    print(B,N,np.round(e,5),np.round(p,6),'period',2*np.pi/(e[0]-e[1]),'sum',sum(p),flush=True)
    for j in range(6):
        w.writerow([B,N,j,e[j],p[j],F[:,j]**2@n,np.sum(F[n==N,j]**2),res[j]])
    for t in np.arange(0.,8.001,.125):
        for keep in (2,6):
            c=F[0,:keep]*np.exp(-1j*t*e[:keep])
            state=F[:,:keep]@c
            vec.writerow([B,N,t,keep,abs(state[0])**2,abs(state)**2@n,1-sum(p[:keep])])
with open('modes.csv','x',newline='') as f,open('few.csv','x',newline='') as g:
    w=csv.writer(f);w.writerow('box N index energy share mean_extras last residual'.split())
    u=csv.writer(g);u.writerow('box N t keep return_probability extras missing_norm2'.split())
    for tag,N in [('skew18',12),('skew18',16),('skew18',18),('box3_10',9),('box3_10',10)]:
        fit(tag,N,-1.98,w,u);f.flush();g.flush()
