"""Independent nonmerging directions. Exact split step, all populations, via unequal-time moments."""
import numpy as np
from scipy.linalg import toeplitz,solve_triangular
def solve(branches,dt,L):
    b=branches
    c,s=np.cos(dt),np.sin(dt)
    a=np.ones(L+1);d=np.zeros(L)
    for j in range(L):
        p=d[j-1::-1]@a[1:j+1]**b if j else 0.
        d[j]=s*a[j]+(c-1)*p
        a[j+1]=c*a[j]-s*p
    G=toeplitz(a[:-1])
    Z=G-np.outer(a[1:],a[1:])
    T=toeplitz(d,np.r_[s,np.zeros(L-1)])
    R=G**(b-1)
    assert abs(Z-T@(G**b)@T.T).max()<1e-9
    def moments(F):
        M=np.zeros_like(F)
        for j in range(L):
            if j:
                u=T[j,:j]
                v=u@(M[:j,:j]*R[:j,:j])
                B=-s*b*T[:j,:j]*R[j,:j]
                B.ravel()[::j+1]+=1
                M[j,:j]=solve_triangular(B,F[j,:j]+b*T[:j,:j]@v,lower=True,check_finite=False)
                M[:j,j]=M[j,:j]
                rem=b*(u@v+2*s*u@(R[j,:j]*M[j,:j]))
            else:rem=0.
            M[j,j]=(F[j,j]+rem)/(1-b*s*s)
        return M
    M=moments(Z)
    W=moments(2*M-Z+b*(b-1)*T@((M**2)*(G**(b-2)))@T.T)
    n=M.diagonal()
    sd=np.sqrt(np.maximum(0,W.diagonal()-n*n))
    return np.c_[np.arange(1,L+1)*dt,n,sd,1+(b-1)*n,a[1:]]
def depth(b,dt,L,steps):
    # Independently iterate finite depth. The root is rotated before descendants.
    c,s=np.cos(dt),np.sin(dt)
    a=np.ones(L+1);M=np.zeros((L,L));W=M.copy()
    for _ in range(steps):
        G=toeplitz(a[:-1]);d=np.zeros(L);new=np.ones(L+1)
        for j in range(L):
            p=d[j-1::-1]@a[1:j+1]**b if j else 0.
            d[j]=s*new[j]+(c-1)*p
            new[j+1]=c*new[j]-s*p
        T=toeplitz(d,np.r_[s,np.zeros(L-1)])
        W=T@(G**b+b*(W+2*M)*G**(b-1)+b*(b-1)*M**2*G**(b-2))@T.T
        M=T@(G**b+b*M*G**(b-1))@T.T
        a=new
    n=M.diagonal()
    return np.c_[np.arange(1,L+1)*dt,n,np.sqrt(np.maximum(0,W.diagonal()-n*n)),1+(b-1)*n,a[1:]]
def brute():
    # Binary labelled tree truncated at 3 generations.
    states=[m for m in range(128) if all(not (m>>i&1) or (m>>((i-1)//2)&1) for i in range(1,7))]
    for dt in [.05,.3]:
        c,s=np.cos(dt),np.sin(dt)
        a=np.zeros(len(states));a[0]=1
        expected=depth(2,dt,3,3)
        assert np.allclose(solve(3,dt,8),depth(3,dt,8,100),rtol=1e-11,atol=1e-11)
        n=np.array(list(map(int.bit_count,states)))
        for j in range(3):
            for f in range(7):
                for i,m in enumerate(states):
                    if not m>>f&1 and m+(1<<f) in states:
                        k=states.index(m+(1<<f))
                        a[i],a[k]=c*a[i]-s*a[k],s*a[i]+c*a[k]
            row=[(j+1)*dt,n@(a*a),np.sqrt((n**2)@(a*a)-(n@(a*a))**2),1+n@(a*a),a[0]]
            assert np.allclose(row,expected[j],atol=1e-12,rtol=1e-12)
if __name__=='__main__':
    brute()
    for dt in [.08,.04,.02,.01]:
        z=solve(3,dt,round(12/dt))
        with open('branches_%g.csv'%dt,'x') as f:np.savetxt(f,z,delimiter=',',header='tau,n,sd,front,empty_amp',comments='')
        print(dt,z[round(2/dt)-1::round(2/dt),1],np.diff(np.log(z[round(2/dt)-1::round(2/dt),3]))/2,flush=True)
