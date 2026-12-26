"""A single deterministic four-family copying event with the construction in front_check.py.
Test symmetrized second derivatives in the flat linearized Ricci expression. No field fit."""
import numpy as np,csv
from pathlib import Path
from scipy.sparse import csr_matrix,eye,diags
from itertools import combinations
here=Path(__file__).resolve().parent
def build(birth,L=12,last=17):
    V=L**3
    e=[]
    for i in range((last+1)*V):
        e.append([i+V+(0 if j==3 else (L**j if i//L**j%L<L-1 else (1-L)*L**j)) if i//V<last else -1 for j in range(4)])
    root=5*V
    if birth:
        for j in range(4):
            queue=[root];copy={root:len(e)}
            for u in queue:
                for k,v in enumerate(e[u]):
                    if k!=j and v>=0 and v not in copy and e[v][j]>=0:
                        copy[v]=len(e)+len(queue);queue.append(v)
            for u in queue:
                assert copy[u]==len(e)
                e.append([v if k==j else copy.get(v,-1) for k,v in enumerate(e[u])])
                e[u][j]=copy[u]
    m=len(e);par=np.full((m,4),-1,int)
    for i,row in enumerate(e):
        for j,y in enumerate(row):
            if y>=0:
                assert par[y,j]<0
                par[y,j]=i
    lev=np.zeros(m,int);deg=(par>=0).sum(1);q=list(np.where(deg==0)[0])
    for i in q:
        for y in e[i]:
            if y>=0:
                deg[y]-=1;lev[y]=max(lev[y],lev[i]+1)
                if not deg[y]:q.append(y)
    assert len(q)==m
    return lev,par
def run(lev,par,rule):
    sel=(lev>=5)&(lev<=13)
    n=len(lev);ids=np.arange(n);I=eye(n,format='csr')
    rng=np.random.default_rng(16)
    s=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    P=[]
    for x in par.T:
        ok=x>=0;P.append(csr_matrix((np.ones(sum(ok)),(ids[ok],x[ok])),shape=(n,n)))
    if rule!='zero':
        fill=I if rule=='self' else diags(1/np.maximum(1,(par>=0).sum(1)))@sum(P)
        P=[p+diags((x<0).astype(float))@fill for p,x in zip(P,par.T)]
    D=[I-sum(P)/4]+[-sum(x*p for x,p in zip(row,P))/4 for row in s.T]
    sig=np.array([-1,1,1,1])
    wave=sum(sig[i]*(d@d) for i,d in enumerate(D))
    breaking=np.zeros(n)
    for i,j in combinations(range(4),2):
        m=P[i]@P[j]-P[j]@P[i]
        breaking+=np.asarray(m.multiply(m).sum(axis=1)).ravel()
    def grad(i,v):return D[i]@v
    def div(h):return sum(sig[i]*grad(i,h[i]) for i in range(4))
    def trace(h):return sum(sig[i]*h[i,:,i] for i in range(4))
    def ein(h):
        a=div(h);z=trace(h);ric=np.zeros_like(h)
        for i in range(4):
            for j in range(4):
                ric[i,:,j]=.5*(grad(i,a[:,j])+grad(j,a[:,i])-wave@h[i,:,j]-.5*(grad(i,grad(j,z))+grad(j,grad(i,z))))
        tr=trace(ric)
        for i in range(4):ric[i,:,i]-=.5*sig[i]*tr
        return ric
    h=rng.normal(size=(4,n,4));h=h+h.transpose(2,1,0)
    xi=rng.normal(size=(n,4));g=np.array([d@xi for d in D]);g+=g.transpose(2,1,0).copy()
    gauge=np.linalg.norm(ein(g),axis=(0,2));bianchi=np.linalg.norm(div(ein(h)),axis=1)
    missing=(par<0).sum(1)
    return [sum(sel),sum(missing[sel]),sum(breaking[sel]>1.e-20),sum(gauge[sel]>1e-10),sum(bianchi[sel]>1e-10),max(gauge[sel]),max(bianchi[sel])]
if __name__=='__main__':
    with open(here/'one_junction.csv','w',newline='') as f:
        out=csv.writer(f);out.writerow('birth rule events missing commutator_rows gauge_rows bianchi_rows max_gauge max_bianchi'.split())
        for birth in [0,1]:
            lev,par=build(birth)
            for rule in ['zero','self','mean']:
                r=run(lev,par,rule)
                print(birth,rule,r)
                out.writerow([birth,rule,*r])
                if not birth:assert max(r[1:])<1e-10
