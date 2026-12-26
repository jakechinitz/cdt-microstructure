"""Independent swaps on the full catalogue through 30, including both signs.
Compare raw vs subtracting the conditional shell mean before running any dynamics.
Keep the earlier native_mix cap, ideal bulk and vacuum parameters."""
from pathlib import Path
import numpy as np,csv
from scipy.sparse import csr_matrix,diags
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from numpy.linalg import norm
here=Path(__file__).resolve().parent
d=np.load(here/'../Native network independent review 2026-12-24/capacity/screen11/energy/active/base.npz')
N=d['N']; n=N/10;aut=d['aut'].astype(float);r=np.loadtxt(here/'native_edges.csv',delimiter=',',skiprows=1,dtype=int)
u,i,j,f=r[r[:,0]==1].T
z=f*np.sqrt(aut[j]/aut[i]/240)
J=csr_matrix((z,(j,i)),shape=(len(N),len(N)))
q=np.eye(len(N),1).ravel(); Q=[q]
for _ in range(2):
    v=J@Q[-1];Q.append(v/norm(v))
Q=np.array(Q)
i,j,a,b=d['sw'].T.astype(int)
D=np.bincount(np.r_[i,j],weights=np.r_[a,b],minlength=len(N))
w=np.sqrt(a*b)
S=csr_matrix((np.r_[w,w],(np.r_[i,j],np.r_[j,i])),shape=J.shape)
L=diags(D)-S
assert norm(L@(aut**(-.5)))<1e-10
J0=J+J.T+diags(-1.9*n)
grid=np.linspace(0,1,21)
H=np.diag(-1.9*np.arange(1,4))+np.diag(np.sqrt([2,6]),1)+np.diag(np.sqrt([2,6]),-1)
target=np.abs(np.array([expm(-1j*t*H)[:,0] for t in grid]))**2
mu=np.array([x@(L@x) for x in Q])
print('shell energy',mu,'outside support',[norm((L@x)[x==0]) for x in Q],flush=True)
assert np.allclose(mu,[x@(D*x) for x in Q])
center=L-diags(mu[n.astype(int)-1])
with open(here/'fifth_swaps.csv','x',newline='') as f:
    out=csv.writer(f);out.writerow('rule strength t p10 p20 p30 TV shape_loss'.split())
    for c in [1/np.sqrt(240),-1/np.sqrt(240),.1,-.1]:
        for label,A in [('raw',L),('center',center)]:
            Y=expm_multiply(-1j*(J0+c*A),q,start=0,stop=1,num=len(grid))
            assert np.max(abs(norm(Y,axis=1)-1))<1e-10
            p=np.array([norm(Y[:,n==k],axis=1)**2 for k in (1,2,3)]).T
            tv=.5*abs(p-target).sum(axis=1)
            loss=1-(abs(Y@Q.T)**2).sum(axis=1)
            for t,v,x,y in zip(grid,p,tv,loss):out.writerow([label,c,t,*v,x,y])
            print(label,c,'peak TV',tv.max(),'peak loss',loss.max(),'p30 end',p[-1,2],flush=True)
            f.flush()
