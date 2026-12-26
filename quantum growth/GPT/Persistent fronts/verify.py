"""Independent set-based construction, plus a direct sparse exponential."""
from evolution import *
from motif import predict
from scipy.sparse.linalg import expm_multiply
def build(d,cap):
    empty=frozenset()
    allstates=[empty]
    index={empty:0}
    edges=[];counts=[];openB=[]
    for s in allstates:
        above=lambda x,i:x[:i]+(x[i]+1,)+x[i+1:]
        below=lambda x,i:x[:i]+(x[i]-1,)+x[i+1:]
        tips=[above(x,i) for x in s for i in range(d) if above(x,i) not in s]
        openB.append(sum(above(x,i) not in s for x in s for i in range(d-3,d)))
        if len(s)==cap:continue
        for y in set(tips) if s else {(0,)*d}:
            if any(y[i] and below(y,i) not in s for i in range(d)):continue
            q=s|{y}
            if q not in index:
                index[q]=len(allstates)
                allstates.append(q)
            edges.append((index[s],index[q]))
    c=np.array([sum(predict([x[-3:]])[0] for x in s) for s in allstates])
    m=np.array([len(s) for s in allstates])
    a,b=np.array(edges).T
    A=sp.csr_matrix((np.ones(len(edges)),(a,b)),shape=(len(m),len(m)))
    h=sp.diags(.0459*c)-(A+A.T)
    u=np.zeros(len(m));u[0]=1.
    z=expm_multiply(-1j*h,u,start=0.,stop=3.,num=len(t))
    x,G,ct=get(d,cap)
    assert np.array_equal(np.bincount(m),ct) and G.nnz==len(edges)
    q=evolve(sp.diags(.0459*x[:,3])-(G+G.T),x,50)
    error=abs((abs(z)**2)@np.array([m,openB]).T-q[:,[1,3]]).max()
    print(d,cap,len(m),len(edges),error)
    assert error<1.e-10
for d in [3,4]:build(d,6)
