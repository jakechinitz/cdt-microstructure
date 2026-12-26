import numpy as np,itertools
from scipy.sparse.linalg import expm_multiply
import scipy.sparse as sp
n,T,r=3,14,.85;h=1/(1+(n-1)/2);S=[s for s in itertools.product(range(T+1),repeat=n) if sum(s)<=T];ix={s:i for i,s in enumerate(S)};I=[];J=[];W=[]
for s in S:
    for a in range(n):
        t=list(s);t[a]+=1;t=tuple(t)
        if t in ix: I.append(ix[s]);J.append(ix[t]);W.append(h*(s[a]+1+.5*sum(min(s[a]+1,s[b]) for b in range(n) if b!=a)))
A=sp.csr_matrix((W,(I,J)),shape=(len(S),)*2);V=np.array([sum(s) for s in S],float);H=(-(A+A.T)+sp.diags(-2*r*V)).tocsc();x=np.zeros(len(S),complex);x[ix[(0,)*n]]=1;w=2*np.sqrt(1-r*r)
for wt in (.8,1.2):
    p=abs(expm_multiply(-1j*H*wt/w,x))**2;print('direct',wt,round(p@V/n,3),round(p@np.array([sum(abs(a-b) for a,b in itertools.combinations(s,2)) for s in S])/(n-1)/(p@V),3))
