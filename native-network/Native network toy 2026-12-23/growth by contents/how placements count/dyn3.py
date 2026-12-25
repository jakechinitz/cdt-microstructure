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
def inf(Hm): # exact long-time average from the start web
    w,V=np.linalg.eigh(Hm);p=np.zeros(len(w));i=0
    while i<len(w):
        j=i
        while j+1<len(w) and w[j+1]-w[j]<1e-9*max(1,abs(w).max()): j+=1
        a=V[:,i:j+1]@V[s,i:j+1];p+=a*a;i=j+1
    return p
print('CORE 10/20/30 cells, 174 webs, start 20')
for nm,K in (('moves only',-k*H),('open moves cost',k*(D-H))):
    for bn,be in (('bend off',0),('rewarded',-.26893),('penalised',.26893)):
        Hm=K+np.diag(be*bend);p=inf(Hm);w,V=np.linalg.eigh(Hm);U=(V*np.exp(-1j*w))@V.T;T=abs(U)**2;q=np.eye(len(co))[s];a=[]
        for t in range(1,2001):
            q=T@q
            if t in (10,100,2000): a.append(q@S)
        print('  %-16s %-9s no records: average size %.2f (10: %.2f 20: %.2f 30: %.2f) | record every tick, after 10, 100, 2000 ticks: %.2f %.2f %.2f'%(nm,bn,p@S,*[p[S==x].sum() for x in (10,20,30)],*a))
u=1/C[co];print('  every kind equally likely: %.2f | every labelled web equally likely: %.2f'%(S.mean(),(u*S).sum()/u.sum()))
print('WIDER 10/20/30/40 cells, 6377 webs, bend off, no records')
mfull=sp.diags(np.sqrt(C))@H1@sp.diags(1/np.sqrt(C));Df=sp.diags(np.asarray(mfull.sum(1)).ravel());v0=np.zeros(N,complex);v0[st]=1
for nm,K,T_ in (('moves only',-k*H1,12.),('open moves cost',k*(Df-H1),12.)):
    X=expm_multiply(-1j*K.tocsc(),v0,start=0,stop=T_,num=61,endpoint=True);P=abs(X)**2;av=P[20:].mean(0);print('  %-16s ticks 4 to 12: average size %.2f'%(nm,av@sz),'shares',[(x,round(av[sz==x].sum(),3)) for x in (10,20,30,40)],'norm %.6f %.0fs'%(P[-1].sum(),time.time()-t0),flush=True)
