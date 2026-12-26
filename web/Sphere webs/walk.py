import sys,numpy as np,itertools
from scipy.sparse import csr_matrix
def walk(P,name):
    M=len(P);f=np.sort(np.concatenate([np.delete(P,i,1) for i in range(5)]),1);o=np.lexsort(f.T);own=np.tile(np.arange(M),5)[o].reshape(-1,2)
    A=csr_matrix((np.ones(2*len(own)),(np.r_[own[:,0],own[:,1]],np.r_[own[:,1],own[:,0]])),(M,M));W=(A+2*csr_matrix((np.ones(M),(range(M),range(M))),(M,M)))/7
    rng=np.random.default_rng(0);s=rng.integers(M,size=60);X=np.zeros((M,60));X[s,range(60)]=1;R=[]
    for t in range(1,201): X=W@X;R.append(X[s,range(60)].mean()-1/M)
    D=lambda p,q:-2*np.log(R[q-1]/R[p-1])/np.log(q/p);
    # how far across: mean steps between pieces
    from scipy.sparse.csgraph import dijkstra
    d=dijkstra(A,indices=s[:12],unweighted=True);print(name,'pieces',M,'walk dimension at 10-25, 25-50, 50-100: %.2f %.2f %.2f'%(D(10,25),D(25,50),D(50,100)),'mean distance %.1f'%d.mean())
for a in sys.argv[1:]: walk(np.loadtxt(a+'.web',dtype=int)[:,::2],a)
