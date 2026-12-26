import pickle,numpy as np,scipy.sparse as sp,time
from scipy.sparse.linalg import expm_multiply
import sys;sys.path[:0]=['/tmp/point','/tmp/patch','/tmp/exact']
ids,sz,C,H1,deg,st=pickle.load(open('graph.pkl','rb'));N=len(ids);t0=time.time()
core=np.where(np.array([True]*N))[0]
# bend of each web is not stored for outer webs: use the core of 174 where it is, full list with bend off
exec(open('/tmp/order/lib.py').read())
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));ix={c:i for i,c in enumerate(ids)}
J=H1.tocoo();fac=np.where(sz[J.row]==sz[J.col],1.,1/3.);H1=sp.csr_matrix((J.data*fac,(J.row,J.col)),shape=H1.shape)
print('squares from the start web: up %.0f, down %.0f'%(sum(H1[st,j]**2 for j in H1[st].indices if sz[j]==30),sum(H1[st,j]**2 for j in H1[st].indices if sz[j]==10)))
co=[ix[c] for d in (L0,L1,n2) for c in d];allw={**L0,**L1,**n2};bend=np.array([nloops(allw[ids[i]])-2*sz[i] for i in co],float);S=sz[co].astype(float);H=H1[co][:,co].toarray();D=np.diag((H1[co][:,co]>0)@np.ones(len(co))*0);s=co.index(st)
# moves open inside the core only
R=np.sqrt(C[co]);dg=(H*(1/R)[None,:]*R[:,None]) # H_ij=sqrt(mn), m_ij=H_ij*sqrt(Ci/Cj)
m=H*np.sqrt(C[co][:,None]/C[co][None,:]);D=np.diag(m.sum(1));k=.514

B=(S[:,None]==S[None,:]).astype(float)
print('RECORD OF SIZE ONLY, every tick')
for nm,K in (('moves only',-k*H),('open moves cost',k*(D-H))):
    for bn,be in (('bend off',0),('rewarded',-.26893),('penalised',.26893)):
        w,V=np.linalg.eigh(K+np.diag(be*bend));U=(V*np.exp(-1j*w))@V.T;r=np.zeros((len(S),)*2,complex);r[s,s]=1;a=[]
        for t in range(1,2001):
            r=(U@r@U.conj().T)*B
            if t in (10,100,2000): p=np.diag(r).real;a.append(p@S)
        print('  %-16s %-9s after 10, 100, 2000 ticks: %.2f %.2f %.2f | shares at the end 10: %.3f 20: %.3f 30: %.3f'%(nm,bn,*a,*[p[S==x].sum() for x in (10,20,30)]),flush=True)
