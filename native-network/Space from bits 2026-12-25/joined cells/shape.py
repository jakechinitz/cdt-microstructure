import numpy as np,sys,time,scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from grow import *
def graph(A):
    r=np.repeat(np.arange(len(A)),[len(a) for a in A]);return sp.csr_matrix((np.ones(len(r)),(r,np.concatenate(A))),shape=(len(A),)*2)
def dims(M,rng):
    N=M.shape[0];d=np.asarray(M.sum(1)).ravel();W=.5*(sp.identity(N)+M@sp.diags(1/d));o=rng.choice(N,min(N,250),replace=False);X=np.zeros((N,len(o)));X[o,np.arange(len(o))]=1;P=[1.]
    for t in range(80):X=W@X;P.append(X[o,np.arange(len(o))].mean())
    P=np.array(P)-1/N;return [-2*np.log(P[b]/P[a])/np.log(b/a) for a,b in((10,20),(20,40),(40,80))]
def cut(M):
    N=M.shape[0];L=sp.diags(np.asarray(M.sum(1)).ravel())-M;w,U=eigsh(L.tocsc(),k=6,sigma=-1e-3,which='LM');best=(1e9,0)
    for j in range(1,6):
        o=np.argsort(U[:,j]);pos=np.empty(N,int);pos[o]=np.arange(N);r,c=M.nonzero();lo=np.minimum(pos[r],pos[c]);hi=np.maximum(pos[r],pos[c]);k=np.zeros(N+1);np.add.at(k,lo+1,.5);np.add.at(k,hi+1,-.5);k=np.cumsum(k)
        for i in range(N//4,3*N//4):
            if k[i]<best[0]:best=(k[i],i)
    return best,w[1]
def flat(L):
    i=lambda t,a,b,c:t*L**3+((a%L)*L+b%L)*L+c%L;A=[[] for _ in range(2*L**3)]
    for a in range(L):
        for b in range(L):
            for c in range(L):
                for x in((a,b,c),(a+1,b,c),(a,b+1,c),(a,b,c+1)):u=i(0,a,b,c);v=i(1,*x);A[u].append(v);A[v].append(u)
    return A
def report(nm,A,rng):
    M=graph(A);D=np.mean([np.mean(list(balls(A,o).values())) for o in rng.choice(len(A),40,replace=False)]);b4=np.mean([len(balls(A,o,4)) for o in rng.choice(len(A),100)]);c,g=cut(M);print('%s cells %d | mean distance %.2f | within 4 steps %.0f | walk dimension %s | narrowest cut %d links (parts %d and %d) | slowest wave %.4f'%(nm,len(A),D,b4,' '.join('%.2f'%x for x in dims(M,rng)),c[0],c[1],len(A)-c[1],g),flush=True)
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1]))
    if sys.argv[1]=='1':
        for L in(7,11):report('flat',flat(L),rng)
    s,res=grow(2560,rng,(640,1280,2560))
    for N,x in res:report('joined',adj(x),rng)
