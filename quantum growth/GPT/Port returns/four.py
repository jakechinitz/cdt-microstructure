"""Local rule on a 4-cycle. Independent power base encoding of the 8-fold symmetry orbits."""
import numpy as np,csv,sys
from pathlib import Path
from itertools import combinations
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import expm_multiply
def run(N):
    stacks=np.diff(np.array(list(combinations(range(N+4),4))),axis=1,prepend=-1)-1
    def code(p):
        def base(x):return x@((N+1)**np.arange(4))
        return np.min([base(np.roll(q,s,axis=1)) for q in (p,p[:,::-1]) for s in range(4)],axis=0)
    labels,heads,inv,m=np.unique(code(stacks),return_index=True,return_inverse=True,return_counts=True)
    inv=inv.ravel()
    p=stacks[heads]
    loc=stacks.sum(1)<N
    x=stacks[loc]
    i=inv[loc]
    k=x[:,0]+1
    j=np.searchsorted(labels,code(x+[1,0,0,0]))
    val=.5*(k+.5*(np.minimum(k,x[:,1])+np.minimum(k,x[:,3])))
    A=coo_matrix((4*val/np.sqrt(m[i]*m[j]),(i,j)),shape=(len(m),)*2).tocsr()
    A=A+A.T
    V=4+p.sum(1);r=abs(p-np.roll(p,1,axis=1))
    D=.5*(4*(V-4)+4-(r-.5*(r>0)).sum(1))
    res=A@np.sqrt(m)/np.sqrt(m)-D
    assert np.max(abs(res[V<4+N]))<1e-10
    H=-A+diags(-1.98*V)
    u=np.zeros(len(p));u[0]=1
    psi=expm_multiply(-2j*H,u)
    P=abs(psi)**2
    assert abs(P.sum()-1)<1e-11 and abs(np.vdot(psi,H@psi)-H[0,0])<1e-10
    print(N,'mean',P@V,'imbalance',P@r.sum(1)/(P@V),'last4',P[V>N].sum())
    for v in range(5,25):
        a=V==v
        yield [N,v,P@V,P[a].sum(),np.average(r[a].sum(1)/v,weights=P[a]),np.average(r[a].sum(1)/v,weights=m[a])]
with open('four.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('cutoff volume mean mass gap uniform'.split())
    for N in [32,52]: w.writerows(run(N))
