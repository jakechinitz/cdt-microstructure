import numpy as np,scipy.sparse as sp,sys,time
from scipy.sparse.linalg import expm_multiply
t0=time.time()
def states(n,T):
    out=[]
    def rec(p,left,mx):
        if len(p)==n: out.append(tuple(p));return
        for k in range(min(left,mx),-1,-1): rec(p+[k],left-k,k)
    rec([],T,T);return out
def ham(n,T,r,form,c=1.,z=None):
    S=states(n,T);ix={s:i for i,s in enumerate(S)};h=1/(c+(n-1)/2);I=[];J=[];W=[];D=np.zeros(len(S))
    from math import factorial
    mult=lambda s:factorial(n)/np.prod([factorial(s.count(x)) for x in set(s)]);M=np.array([mult(s) for s in S])
    for i,s in enumerate(S):
        for a in range(n):
            if a and s[a]==s[a-1]: continue           # one representative of equal lines, times how many
            cnt=s.count(s[a]);w=(s[a]+1)*h*(c+sum(x>s[a] for x in s));D[i]+=cnt*w
            t=list(s);t[a]+=1;t=tuple(sorted(t,reverse=True));j=ix.get(t)
            if j is not None: I.append(i);J.append(j);W.append(cnt*w*np.sqrt(M[i]/M[j]))
        for a in range(n):
            if s[a] and (a==n-1 or s[a+1]!=s[a]):
                t=list(s);t[a]-=1;D[i]+=s.count(s[a])*s[a]*h*(c+sum(x>t[a] for q,x in enumerate(s) if q!=a))
    A=sp.csr_matrix((W,(I,J)),shape=(len(S),)*2);V=np.array([sum(s) for s in S],float);sl=np.array([sum(abs(x-y) for x in s for y in s)/(n-1)/2 for s in S])*1.
    H=-(A+A.T)+sp.diags(-2*r*V if form=='price' else -D+2*(1-r)*V);return H.tocsc(),V,sl
def exact(n,T,r,form,wts):
    H,V,sl=ham(n,T,r,form);w=2*np.sqrt(1-r*r);x=np.zeros(len(V),complex);x[-1]=1;t=0;o=[]
    assert V[-1]==0
    for wt in wts:
        x=expm_multiply(-1j*H*(wt/w-t),x);t=wt/w;p=abs(x)**2;v=p@V;o.append((v/n,p@sl/v,p[V>.95*T].sum(),p.sum()-1))
    return o,len(V)
if __name__=='__main__':
    wts=[.8,1.2,1.6,2.0]
    for form in ('price','move'):
        for n,T in ((2,150),(3,130),(4,110),(7,52)):
            o,m=exact(n,T,.85,form,wts);print('%s lines %d states %d: units a line %s | split %s | lost %.0e  %.0fs'%(form,n,m,np.round([a[0] for a in o],3).tolist(),np.round([a[1] for a in o],3).tolist(),o[-1][2],time.time()-t0),flush=True)
    print('even web units a line',np.round([4/(4*(1-.85**2))*np.sinh(x/2)**2 for x in wts],3))
