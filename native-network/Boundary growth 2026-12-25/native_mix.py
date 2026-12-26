"""Keep all archived shapes through N=30, allow independent swaps with a symmetric kinetic term."""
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
z=f*np.sqrt(aut[j]/aut[i]);z*=np.sqrt(2)/norm(z[i==0])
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
grid=np.linspace(0,1,41)
H=np.diag(-1.9*np.arange(1,4))+np.diag(np.sqrt([2,6]),1)+np.diag(np.sqrt([2,6]),-1)
target=np.abs(np.array([expm(-1j*t*H)[:,0] for t in grid]))**2
print('out degrees launch states',D[Q[1]>0],Q[2]**2@D)
with open(here/'native_mix.csv','w',newline='') as f:
    out=csv.writer(f);out.writerow('rule strength t p10 p20 p30 TV shape_loss'.split())
    for label,A in [('adj',S),('kinetic',S-diags(D))]:
        for c in [0,.01,.03,.1]:
            if label=='kinetic' and not c:continue
            Y=expm_multiply(-1j*(J0+c*A),q,start=0,stop=1,num=len(grid))
            assert np.max(abs(norm(Y,axis=1)-1))<1e-10
            p=np.array([norm(Y[:,n==k],axis=1)**2 for k in (1,2,3)]).T
            tv=.5*abs(p-target).sum(axis=1)
            loss=1-(abs(Y@Q.T)**2).sum(axis=1)
            for t,v,x,y in zip(grid,p,tv,loss):out.writerow([label,c,t,*v,x,y])
            print(label,c,'peak TV',tv.max(),'peak loss',loss.max(),'p30 end',p[-1,2],flush=True)
