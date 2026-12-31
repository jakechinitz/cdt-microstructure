# How many binary channels does a reversible record of a channel need? Kraus rank = rank of the Choi matrix.
import numpy as np
I=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=1j*X@Z
def choi(f):
    C=np.zeros((4,4),complex)
    for i in range(2):
        for j in range(2):
            E=np.zeros((2,2));E[i,j]=1;C+=np.kron(E,f(E))
    return C
maps={'no renewal (identity)':lambda r:r,'phase record only':lambda r:(r+Z@r@Z)/2,
 'complete renewal, one tick':lambda r:np.trace(r)*I/2,'weak renewal, 10 percent':lambda r:.9*r+.1*np.trace(r)*I/2}
one=maps['complete renewal, one tick'];maps['complete renewal, seven ticks, end to end']=lambda r:one(one(one(one(one(one(one(r)))))))
for n,f in maps.items():
    k=np.linalg.matrix_rank(choi(f),tol=1e-9);print('%-42s record states %d = %.0f channels, present 1, total %.0f'%(n,k,np.log2(k),1+np.log2(k)))
print('keeping the record of every tick:',{t:1+2*t for t in range(8)})
