"""Independent checks of the composition law, alternate counting, fluctuations and a changing vacuum."""
import numpy as np, csv, math
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import solve_ivp
def compositions(n,m):
    if m==1:
        yield (n,);return
    for i in range(n+1):
        for x in compositions(n-i,m-1):yield (i,)+x
def test(n,m,coeff,weight):
    X=list(compositions(n,m));Y=list(compositions(n+1,m))
    def states(X):
        p=np.array([weight(x) for x in X])
        return p/np.linalg.norm(p)
    p=states(X);q=states(Y)
    where={y:i for i,y in enumerate(Y)}
    C=np.zeros((len(X),m),int);w=np.empty((len(X),m))
    for i,x in enumerate(X):
        for k,z in enumerate(x):
            y=list(x);y[k]+=1;C[i,k]=where[tuple(y)];w[i,k]=coeff(z)
    A=coo_matrix((w.ravel(),(C.ravel(),np.repeat(np.arange(len(X)),m))),shape=(len(Y),len(X))).tocsr()
    u=A@p;d=A.T@q;h=q@u
    return h,np.linalg.norm(u-h*q)/np.linalg.norm(u),np.linalg.norm(d-h*p)/np.linalg.norm(d)
def uniform(_):return 1.
def labeled(x):return math.prod(1/math.sqrt(math.factorial(n)) for n in x)
def changing():
    # Independent unitary propagation versus closed moments, no target expansion curve.
    N=140;n=np.arange(N);v=n+.5
    def ell(t):return .15+.65*(1-np.cos(1.3*t))
    def rhs(t,z):
        p=z[:N];x,y,w=z[N:]
        d=ell(t)-2
        hp=d*v*p;hp[1:]+=n[1:]*p[:-1];hp[:-1]+=n[1:]*p[1:]
        return np.r_[-1j*hp,2*w,-d*w,2*x+d*y]
    initial=np.zeros(N+3,complex);initial[0]=1;initial[N]=.5
    r=solve_ivp(rhs,(0.,1.7),initial,method='DOP853',rtol=2e-11,atol=1.e-13,t_eval=np.linspace(0,1.7,35))
    assert r.success
    for t,z in zip(r.t,r.y.T):
        p=z[:N];m=z[N:].real
        c=p[1:].conj()@(p[:-1]*n[1:])
        obs=[abs(p)**2@v,c.real,c.imag]
        yield [t,ell(t),*obs,*m,max(abs(m-obs)),abs(p[-1])**2]
if __name__=='__main__':
    with open('pair_group.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('subblocks N steps weight matrix_element upward_leak downward_leak'.split())
        for m in [2,3,5]:
            for n in [0,1,3,7,12]:
                for label,g in [('linear',lambda i:i+1),('flat',lambda i:1),('root',lambda i:math.sqrt(i+1))]:
                    for typ,W in [('equal',uniform),('labelled',labeled)]:
                        h,x,y=test(n,m,g,W)
                        if (label,typ) in [('linear','equal'),('root','labelled')]:
                            exact=math.sqrt((n+1)*(n+m if typ=='equal' else m))
                            assert abs(h-exact)<1.e-10 and max(x,y)<1.e-12
                        w.writerow([m,n,label,typ,h,x,y])
    with open('pair_changing.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('time density V K1 K2 predV predK1 predK2 max_err top_probability'.split());w.writerows(changing())
    # Constraint rank on finite stencils. Unknowns are link values g(0)...g(k-1).
    for k in (5,20,80):
        rows=[]
        for n in range(2,k+1):
            for j in range(1,n):
                r=np.zeros(k)
                r[n-1]+=1;r[j-1]-=1;r[n-j-1]-=1
                rows.append(r)
        assert np.linalg.matrix_rank(rows)==k-1 and not np.any(np.asarray(rows)@np.arange(1,k+1))
        print(k,'links, 1 remaining freedom')
    a=np.genfromtxt('pair_changing.csv',delimiter=',',names=True)
    print('dynamic error',max(a['max_err']),'edge',max(a['top_probability']))
