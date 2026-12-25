import pickle,numpy as np
from collections import Counter
from scipy.linalg import expm
import sys;sys.path[:0]=['/tmp/point','/tmp/patch','/tmp/exact'];src=open('/tmp/order/lib.py').read();exec(src)
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));C=list(L1);ix={c:i+1 for i,c in enumerate(C)};N=len(C)+1;M_=np.zeros((N,N))
for c in C:
    for m,d in m1[c]: M_[ix[c],ix[d]]+=1
j=ix[next(iter(n1))];M_[0,j]=1200;M_[j,0]=1
deg=np.array([28800]+[A[c] for c in C],float);w=1/deg
print('two-way counts agree:',np.allclose(w[:,None]*M_,(w[:,None]*M_).T));H1=np.sqrt(M_*M_.T);D=np.diag(M_.sum(1))
b=np.array([20]+[nloops(L1[c])-40 for c in C],float);print('labelled webs, joined : separate = %.0f : 1'%(w[1:].sum()/w[0]),'| moves open: separate',int(M_[0].sum()),'joined',sorted(set(M_[1:].sum(1).astype(int))),'| bend: separate 20, joined',sorted(set(b[1:].astype(int))))
k=.514;res=[]
for nm,K in (('moves only',-k*H1),('open moves cost',k*(D-H1))):
    for bn,be in (('bend off',0),('bend rewarded',-.26893),('bend penalised',.26893)):
        U=expm(-1j*(K+np.diag(be*b)));out=[]
        for rec in (False,True):
            r=np.zeros((N,N),complex);r[0,0]=1;p=[]
            for t in range(1,101):
                r=U@r@U.conj().T
                if rec: r=np.diag(np.diag(r))
                if t>=50: p.append(1-r[0,0].real)
            out.append(np.mean(p))
        res+=out;print('%-16s %-15s joined: no records %.4f | a record every tick %.4f'%(nm,bn,*out))
print('lowest %.4f highest %.4f'%(min(res),max(res)))
# how fast with records, open moves cost
U=expm(-1j*k*(D-H1));T=abs(U)**2;print('chance per tick: join %.2e, undo (from the joined web) %.2e, average undo over all joined webs %.2e'%(1-T[0,0],T[0,j],(T[0,1:]*w[1:]).sum()/w[1:].sum()))
for k2 in (.05,.2,1.): 
    U=expm(-1j*k2*(D-H1));T=abs(U)**2;q=np.linalg.matrix_power(T,100)[1:,0].sum();U2=expm(1j*k2*H1);T2=abs(U2)**2;print('strength %.2f, records, after 100 ticks: open moves cost %.3f, moves only %.3f'%(k2,q,np.linalg.matrix_power(T2,100)[1:,0].sum()))
print('--- long run with records')
for nm,K in (('moves only',-k*H1),('open moves cost',k*(D-H1))):
    for bn,be in (('bend off',0),('rewarded',-.26893),('penalised',.26893)):
        T=abs(expm(-1j*(K+np.diag(be*b))))**2;print(nm,bn,[(n_,round(np.linalg.matrix_power(T,n_)[1:,0].sum(),5)) for n_ in (100,1000,10000,1000000)])
