"""Independent exact order counts and short-pulse checks. No late-time fit."""
from live_sim import *
from math import factorial
import math
from scipy.sparse.linalg import expm_multiply,LinearOperator
def orders():
    data=np.load('live_masks.npz')
    i,j,root,mass,holes,lev=[data[z] for z in ('i','j','roots','mult','holes','lev')]
    val=data['x']*np.sqrt(mass[i]/mass[j])
    assert abs(val-np.rint(val)).max()<1e-10
    # Integer recurrence on per-mask prefix counts, without amplitudes.
    ways=[0]*len(mass);ways[0]=1
    for p,q,b in zip(i,j,np.rint(val).astype('i')):
        assert p<q
        ways[q]+=ways[p]*int(b)
    print('legal connected orders to fill one cut',ways[-1],'of',factorial(21),'ratio',ways[-1]/factorial(21))
    print('one-destination leading amplitude',ways[-1]/factorial(22))
    return ways[-1]
def connected_count():
    # Independent direct recursion. An unused item can be activated only
    # through a link to the exterior or to an already active item.
    from numba import njit
    @njit
    def direct(bits):
        total=np.zeros(N,np.uint64);total[0]=1
        support=np.full(N,3072,np.int32)
        for x in range(N):
            if total[x]==0:continue
            for j,b in enumerate(bits):
                if not (x>>j&1) and b&support[x]:
                    y=x|(1<<j)
                    total[y]+=total[x]
                    support[y]=support[x]|b
        return total[-1],np.count_nonzero(total)
    return direct(np.array([(1<<a)|(1<<b) for a,b in bonds],np.int32))
def short(x):
    op,start,idx,E,S,R,*_=construct()
    state=start.copy();a=start.copy();terms=[]
    for j in range(1,51):
        a=op(a)*(x/j)
        state+=(-1 if j%4 in (1,2) else 1)*a
        if j in (22,32,40,50):terms.append(float(sum(state[idx[1+R:-1]]**2)))
    p=state**2
    print('gt',x,'closed up after 22/32/40/50 terms',terms,'closed down',p[idx[-1]],'active >20',p[S>20].sum(),'active <20',p[S<20].sum(),'swap',sum(p[idx[1:1+R]]),'norm error',abs(p.sum()-1))
    assert abs(terms[-2]/terms[-1]-1)<1e-10
    assert abs(p.sum()-1)<1e-10
    return terms[0]
def check_small():
    op,y,idx,E,S,R,*_=construct(10)
    A=LinearOperator((len(y),len(y)),matvec=lambda v:op(np.ravel(v)),rmatvec=lambda v:op(np.ravel(v)),dtype=float)
    # Real parity representation. Norm-preserving, conjugate to exp(-ixH).
    def apply(v):return np.where(E%2,1.,-1.)*op(np.ravel(v))
    W=LinearOperator(A.shape,matvec=apply,rmatvec=lambda v:-apply(v),dtype=float)
    p=expm_multiply(4*pi*W,y,traceA=0)
    q=expm_multiply(-4*pi*W,p,traceA=0)
    t,Z,*_=evolve(10,1)
    check=np.array([p[idx[0]]**2,sum(p[idx[1:1+R]]**2),sum(p[idx[1+R:-1]]**2),p[idx[-1]]**2,1-sum(p[idx]**2)])
    print('independent cap 10 forward probability discrepancy',max(abs(check-Z[-1])),'reverse residual',np.linalg.norm(q-y))
    assert np.linalg.norm(q-y)<1e-9 and max(abs(check-Z[-1]))<1e-10
if __name__=='__main__':
    a=orders();b,n=connected_count()
    print('direct recursion',b,'masks',n)
    assert a==b and n==1126463
    x=.044;leading=short(x)
    assert abs(leading/(40*(a/factorial(22))**2*x**44)-1)<1e-10
    check_small()
