"""Three independent spatial widths. Euclidean direct angle check and Lorentzian
linear shear along the free isotropic histories. No fits or noise."""
from growth_shell import topology,features,combinations,math,np,defaultdict,here,csv
from growth_rate import terms
import mpmath as mp
from scipy.optimize import brentq
mp.mp.dps=40
def J(a,b,T):
    # continuation T_E=i*T. Lambda=3 held fixed. beta=(x,-x,0).
    u=[(y-x)/(2*T) for x,y in zip(a,b)]
    out=0
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        z=u[j]*u[k]/mp.sqrt((1-u[j]**2)*(1-u[k]**2))
        out+=-2*(b[j]*b[k]-a[j]*a[k])*mp.atanh(u[i])+2*T*(a[i]+b[i])*mp.sqrt(1-u[j]**2-u[k]**2)*mp.asin(z)
    # Exact integral by Simpson on product of three linear widths
    return out-3*T*(mp.fprod(a)+4*mp.fprod([(x+y)/2 for x,y in zip(a,b)])+mp.fprod(b))/6
def direct():
    X,S=topology(2,3)
    a=np.array([2.,2.1,2.3]);b=np.array([2.4,2.,2.6]);T=1.8
    Y=X.copy();Y[:,1:]=(X[:,1:]-.5)*(a+(b-a)*X[:,:1]);Y[:,0]*=T
    L=Y[S[:,1:]]-Y[S[:,:1]]
    V=np.abs(np.linalg.det(L)).sum()/24
    N=np.vstack((-np.ones(4),np.eye(4)))
    W=N@np.linalg.inv(L@L.transpose(0,2,1))@N.T
    rings=defaultdict(list)
    for i,j in combinations(range(5),2):
        f=[k for k in range(5) if k not in (i,j)]
        th=np.arccos(-W[:,i,j]/np.sqrt(W[:,i,i]*W[:,j,j]))
        for vertices,angle in zip(S[:,f],th):rings[tuple(sorted(vertices))].append(angle)
    total=0
    for f,angles in rings.items():
        tag=features(X[list(f)])
        if len(tag)<2:continue
        mult=2 if tag[0][0]==0 else 4
        e=Y[list(f)[1:]]-Y[f[0]]
        A=math.sqrt(np.linalg.det(e@e.T))/2
        total+=A*(math.pi/2-sum(angles)) # pi/2 at both open ends and internal sides
    # Undo continuation, including volume term.
    expr=complex(1j*J(list(a),list(b),-1j*T))
    print('direct anisotropic',total,V,'difference',abs(total-3*V-expr))
    assert abs(total-3*V-expr)<1.e-10
def hess(a,b,t):
    a,b,t=map(mp.mpf,(a,b,t))
    def shape(a,q):return [a*mp.exp(q),a*mp.exp(-q),a]
    def s(x,y):return J(shape(a,x),shape(b,y),t)
    # Exchange axes x and y gives exact parity under simultaneous sign reversal
    e=mp.mpf('1e-12')
    c=s(0,0)
    return np.array([float(v) for v in (2*(s(e,0)-c)/e**2,(s(e,e)-s(e,-e))/(2*e**2),2*(s(0,e)-c)/e**2)])
def solve(m):
    a=.8/m;start=a;t=.5/m;oldp=None
    y0=np.array([0.,1.]);last=None
    out=[]
    for j in range(4*m):
        def pm(u,side):
            b=a+2*t*u;f,df,_=terms(u)
            return t*(6*f-3*(a*a+b*b)/4)+(a+b)*(side*3*df-1.5*t*(a if side<0 else b))
        if oldp is None:
            u=brentq(lambda x:24*terms(x)[2]-3*(a*a+(a+2*t*x)**2),0,.49,xtol=1.e-17,maxiter=400)
        else:u=brentq(lambda x:oldp+pm(x,-1),-.49,.49,xtol=1.e-17,maxiter=400)
        oldp=pm(u,1);b=a+2*t*u
        aa,ab,bb=hess(a,b,t)
        if last is None:y1=np.array([t,1.])
        else:y1=-(last+aa*y0)/ab
        last=ab*y0+bb*y1
        if b>=2*start:
            b/=2;last/=8;oldp/=4
        vel=(y1-y0)/t
        y0=y1;a=b
        out.append([m,(j+1)*t,*y1,*vel,math.exp(-3*j*t)])
    print('last step',*out[-1])
    return out
if __name__=='__main__':
    direct()
    rows=[]
    for m in (8,16,32,64,128):
        rows.extend(solve(m))
    with open(here/'growth_shear.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m time beta_from_rate beta_from_offset rate_from_rate rate_from_offset continuum_interval_ratio'.split());w.writerows(rows)
