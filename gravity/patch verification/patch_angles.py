"""Independent high-precision angle evaluation on a periodic shear, four phase classes.
No history sampling. The only inputs to the angle evaluation are shared squared lengths."""
from patch_exact import *
import csv,mpmath as mp
from functools import lru_cache
mp.mp.dps=53
def lift_matrix(z):
    b=s.symbols('b0:4'); w=s.Matrix(b)
    out=[]
    for m in range(1,16):
        d=s.Matrix(bits(m));I=[j for j in axes if d[j]]
        R=d*d.T
        for n in range(2,len(I)+1):
            f=(-1)**(n+1)*sum(s.prod(b[i] for i in c) for c in combinations(I,n))
            grad=s.Matrix([f.diff(x) for x in b])
            R+=(d*grad.T+grad*d.T)/n-d.dot(w)*s.hessian(f,b)/(n*(n-1))
        R=R.subs({u:1-v for u,v in zip(b,z)})
        out.append([s.expand((1+(i!=j))*R[i,j]) for i,j in modes])
    return s.Matrix(out)
@lru_cache(None)
def stencil(label):
    with open(here/'angle_stencil.csv') as f:
        return [(int(x['first_mask'])-1,int(x['second_mask'])-1,tuple(int(x['dx%d'%i]) for i in axes),s.Rational(x[label])) for x in csv.DictReader(f)]
def symbol(z,label):
    K=s.zeros(15)
    for i,j,d,c in stencil(label):
        K[i,j]+=c*s.prod(b**(-x) for x,b in zip(d,z))
    return K
def phase(m):return sum(i*j for i,j in zip(bits(m),sgn))%4
sgn=(1,1,-1,-1)
def angle_sum(lengths):
    # Latest corner class j on each triangle. A hinge is uniquely its two successive nonempty step sets.
    rings={}
    for phase0 in range(4):
        for perm in orders:
            masks=paths(perm)
            sq=mp.matrix(5)
            for a,b in pairs:
                x,y=masks[a],masks[b]
                sq[a,b]=sq[b,a]=lengths[(phase0+phase(y))%4][(x^y)-1]
            gram=mp.matrix(4)
            for i in range(1,5):
                for j in range(1,5):
                    gram[i-1,j-1]=(sq[0,i]+sq[0,j]-sq[i,j])/2
            W=gram**-1
            n=mp.matrix([[-1,-1,-1,-1],[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
            U=n*W*n.T
            for i,j in pairs:
                theta=mp.acos(-U[i,j]/mp.sqrt(U[i,i]*U[j,j]))
                a,b,c=[v for v in corners if v not in (i,j)]
                area=mp.sqrt(sq[a,b]*sq[b,c]-((sq[a,b]+sq[b,c]-sq[a,c])/2)**2)/2
                key=((phase0+phase(masks[c]))%4,masks[a]^masks[b],masks[b]^masks[c])
                A,angles=rings.setdefault(key,(area,[]))
                assert abs(A-area)<mp.mpf('1e-44')
                angles.append(theta)
    assert len(rings)==200 and sum(len(t) for a,t in rings.values())==960
    return [(k,A,len(t),2*mp.pi-sum(t)) for k,(A,t) in sorted(rings.items())]
def main():
    z=[(-s.I)**x for x in sgn]
    P=lift_matrix(z)
    u=s.Matrix([1,-1,0,0]);v=s.Matrix([0,0,1,-1])
    h=(u*v.T+v*u.T)/2
    e=P*s.Matrix([h[i,j] for i,j in modes])
    K=symbol(z,'euclidean')
    predicted=(e.conjugate().T*K*e)[0].expand()/2
    assert predicted!=0
    print('normalized shear Hessian per block',predicted)
    r=-s.Rational(1,6)
    base=[mp.mpf(str(s.N(sum(bits(i))+r*sum(bits(i))**2,58))) for i in range(1,16)]
    ds=[[mp.mpf(str(s.N(s.re(s.I**k*t),58))) for t in e] for k in range(4)]
    # The failing frame orientation of mix_exact has h=0 exactly.
    W=s.zeros(4);W[3,1]=1;W[1,3]=-1;W[3,2]=s.I;W[2,3]=-s.I
    assert W+W.T==s.zeros(4)
    assert lift_matrix([-1,-s.I,1,1])*s.zeros(10,1)==s.zeros(15,1)
    def action(t,save=False):
        rings=angle_sum([[a+t*b for a,b in zip(base,row)] for row in ds])
        if t==0:
            print('counts',Counter(x[2] for x in rings),'flat residual',float(max(abs(x[3]) for x in rings)))
            assert max(abs(x[3]) for x in rings)<mp.mpf('1e-45')
        if save:
            with open(here/'patch_hinges.csv','w',newline='') as stream:
                out=csv.writer(stream);out.writerow('phase mask1 mask2 wedges area deficit area_deficit'.split())
                for k,A,num,delta in rings:out.writerow([*k,num,mp.nstr(A,24),mp.nstr(delta,24),mp.nstr(A*delta,24)])
            print('shear: nonflat',sum(abs(x[3])>mp.mpf('1e-35') for x in rings),'largest angle',float(max(abs(x[3]) for x in rings)))
        return sum(a*d for k,a,n,d in rings)*mp.sqrt(3)/4
    S0=action(0)
    for y in ['0.01','0.001','0.0001','1e-8']:
        t=mp.mpf(y)
        z=(action(t,y=='0.01')+action(-t)-2*S0)/t**2
        err=abs(z-mp.mpf(int(predicted.p))/int(predicted.q))
        print(y,mp.nstr(z,20),mp.nstr(err,5),flush=True)
    assert err<mp.mpf('1e-13')
if __name__=='__main__':main()
