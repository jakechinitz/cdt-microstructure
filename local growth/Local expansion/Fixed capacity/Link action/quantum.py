from predict import *
import math
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
def ribbon(n):
    # K4,4 with the four bonds from B01 to A01 replaced by a chain.
    # Unit t comprises A[4+2t:6+2t], B[4+2t:6+2t]. Marked ends.
    nodes=4+2*n
    J=np.zeros((nodes,nodes),int);J[:4,:4]=1;J[:2,:2]=0
    slot=0
    for j in range(n):
        a=4+2*j
        J[slot:slot+2,a:a+2]=1
        J[a:a+2,a:a+2]=1;slot=a
    J[slot:slot+2,:2]=1
    assert np.all(J.sum(0)==4) and np.all(J.sum(1)==4)
    assert connected_components(csr_matrix(J@J.T),directed=False,return_labels=False)==1
    return J
def check_graph():
    z=0
    for n in range(21):
        J=ribbon(n)
        for k in range(n+1):
            l=0 if k==0 else 2*k+2
            r=0 if k==n else 2*k+4
            assert np.all(J[l:l+2,r:r+2]==1)
            a=len(J)
            b=np.pad(J,((0,2),(0,2)))
            b[l:l+2,r:r+2]=0;b[l:l+2,a:]=1;b[a:,a:]=1;b[a:,r:r+2]=1
            p=np.r_[0:4+2*k,a:a+2,4+2*k:a]
            assert np.array_equal(b[p][:,p],ribbon(n+1));z+=1
    return z
def operators(N,delta,lam,sign=1):
    g=sign*.75/delta
    beta=lam*delta-2*g
    n=np.arange(N)+.5
    upper=diags(np.arange(1,N,dtype=float),1,shape=(N,N),format='csr')
    H=beta*diags(n)+g*(upper+upper.T)
    v=1j*g*(upper-upper.T)
    return H.tocsr(),n,v,g,beta
def packet(n,delta,h=0.,sharp=False):
    if sharp:
        x=np.zeros_like(n,dtype=complex);x[0]=1;return x
    x=np.exp(-((n-70.5)/14)**2-2j*h*delta*n)
    return x/np.linalg.norm(x)
def moments(x,n,v,H,g,beta,t):
    # Algebra in the infinite chain. x vanishes far below the array cutoff.
    R=4*g*g-beta*beta
    row=expm(t*np.array([[0,1,0],[R,0,beta],[0,0,0]]))[0]
    y=row[0]*n*x+row[1]*(v@x)+row[2]*(H@x)
    mu=np.vdot(x,y).real
    rel=np.linalg.norm(y-mu*x)/mu
    return mu,rel
def case(delta,lam,sign,h,sharp=False):
    H,n,v,g,beta=operators(1536 if delta<.1 else 768,delta,lam,sign)
    x=packet(n,delta,h,sharp);err=0.
    q=expm_multiply(-1j*.35*H,x)
    actual=np.sum(n*abs(q)**2);rel=np.linalg.norm((n-actual)*q)/actual
    pred,spread=moments(x,n,v,H,g,beta,.35)
    err=max(abs(pred/actual-1),abs(spread-rel),abs(np.linalg.norm(q)-1))
    assert err<1.e-8,err
    m={t:moments(x,n,v,H,g,beta,t) for t in [0,.35,1,2,3,5,6,8]}
    rate=np.log(m[6][0]/m[5][0])/3
    return dict(delta=delta,vac=lam,sign=sign,h=h,sharp=sharp,test=err,rate=rate,
        limit=math.sqrt(max(0,4*g*g-beta*beta))/3,moments=m)
def spatial():
    rng=np.random.default_rng(162);ans=[]
    for m in [4,6,9,16]:
        x=rng.standard_normal((m,)*3);cols=np.stack([x]+[np.roll(x,-1,i) for i in range(3)])
        mid=cols.mean(0)
        star=np.sum((cols-mid)**2)*2*(m/3)**2
        force=cols[0]-mid
        for i in range(3):force+=np.roll(cols[i+1]-mid,1,i)
        force*=2*(m/3)**2
        a=lap(x)
        ans.append(dict(n=m,action=abs(star/(x*a).sum()-1),force=np.linalg.norm(force-a)/np.linalg.norm(a)))
    return ans
def kinetic():
    rng=np.random.default_rng(147)
    ans=[]
    for j in range(20):
        X=rng.normal(size=(3,3));g=X@X.T+.1*np.eye(3)
        V=np.sqrt(np.linalg.det(g));d=.5*V*np.linalg.inv(g)
        val=(np.trace(d@g@d@g)-.5*np.trace(d@g)**2)/V
        ans.append(abs(-8*val/(3*V)-1))
    return max(ans)
if __name__=='__main__':
    o=out('algebra')
    rows=[case(d,3,1,.85) for d in [.25,.125,.0625]]
    rows.extend([case(.125,.75,1,.85),case(.125,0,1,.85),case(.125,3,-1,.85),case(.125,3,1,0.),case(.125,3,1,0.,True)])
    r=dict(graph=check_graph(),kinetic=kinetic(),spatial=spatial(),rows=rows)
    save(o/'result.json',r);print(r['graph'],r['kinetic'],r['spatial'])
    for d in rows:print(*(d[k] for k in ['delta','vac','sign','h','sharp','test','rate','limit']),d['moments'][6])
