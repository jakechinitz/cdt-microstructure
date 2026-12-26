"""Four adjacent stacks on a cycle. Exact orbit reduction by translations and reflection."""
import csv,time
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import expm_multiply
def canonical(x,M):
    w=M**np.arange(4)
    return np.minimum.reduce([np.roll(y,j,axis=1)@w for y in (x,x[:,::-1]) for j in range(4)])
def build(N):
    # compositions of n<=N encoded by four separators
    x=np.diff(np.array(list(combinations(range(N+4),4))),axis=1,prepend=-1)-1
    M=N+2
    _,ii,idx,b=np.unique(canonical(x,M),return_index=True,return_inverse=True,return_counts=True)
    idx=idx.ravel()
    y=x[ii];n=y.sum(1);V=4+n
    raw=(x.sum(1)<N)
    i=idx[raw]
    h=x[raw]
    # sum entries over every edge in each orbit divided by sqrt(b_i*b_j)
    codes=canonical(y,M)
    j=h.copy();j[:,0]+=1
    k=np.searchsorted(codes,canonical(j,M))
    assert np.all(codes[k]==canonical(j,M))
    contacts=(h[:,1]>h[:,0]).astype(int)+(h[:,3]>h[:,0])
    val=4*(1+h[:,0])/np.sqrt(b[i]*b[k])
    r=abs(y-np.roll(y,1,axis=1))
    return i,k,val,contacts,V,b,r
def test(data,c,diag_law,N,writer=None):
    i,k,val,m,V,b,r=data
    # c=None is equal coupling. Otherwise one base and up to two neighbours.
    factor=0 if c is None else 1/(c+1)
    A=coo_matrix((val*(1+factor*(m-1)),(i,k)),shape=(len(V),)*2).tocsr()
    A=A+A.T
    D=2*V-4-factor*np.maximum(1,r).sum(1)
    res=A@np.sqrt(b)/np.sqrt(b)-D
    assert max(abs(res[V<N+4]))<1e-10 and max(res)<1e-10
    H=-A+diags(-1.98*V if diag_law=='fixed' else -D+.02*V-4)
    init=np.zeros(len(V));init[0]=1
    t=np.linspace(0,2,21)
    u=expm_multiply(-1j*H,init,start=0,stop=2,num=len(t))
    p=abs(u)**2
    mean=p@V
    err=abs(p.sum(1)-1)
    e=abs(np.sum(u.conj()*(H@u.T).T,axis=1)-H[0,0])
    assert err.max()<1e-10 and e.max()<1e-9
    if diag_law=='fixed': assert min( p@D-1.98*(mean-4))>-1e-8
    if writer is not None:
        for n0 in range(1,25):
            sel=V==4+n0
            dif=r[sel].sum(1)/(4+n0)
            uniform=np.average(dif,weights=b[sel])
            for j in [10,15,20]:
                mass=p[j,sel].sum()
                rough=p[j,sel]@dif/mass
                writer.writerow([N,c,diag_law,t[j],4+n0,mass,rough,uniform,rough/uniform])
    return np.column_stack([t,mean,np.sqrt(np.maximum(0,p@(V**2)-mean**2)),(p@r.sum(1))/mean,
                            p@(r.sum(1)/V),p[:,V>N].sum(1),err,e])
if __name__=='__main__':
    for N in (32,52):
        st=time.monotonic()
        data=build(N)
        print('N',N,'orbits',len(data[4]),flush=True)
        with open('ring_%s.csv'%N,'x',newline='') as f:
            w=csv.writer(f);w.writerow('c diagonal gt mean sd diff_over_mean mean_of_diff_ratio last4 norm_error energy_error'.split())
            for c,mode in [(None,'fixed'),(1,'fixed'),(1,'divergence')]:
                rows=test(data,c,mode,N)
                w.writerows([[c,mode,*row] for row in rows]); f.flush()
                print(c,mode,rows[-1],round(time.monotonic()-st,1),flush=True)
