"""An extra, deterministic length postulate. Retain q(1)..q(5)."""
from direct import *
import numpy as np
from fractions import Fraction as Q
from math import pi,sqrt
@lru_cache(None)
def cov(m,memory=4):
    if m==0:return Q(10,9)
    if m<=memory:return -Q(2,9)
    return -sum(cov(m-i,memory) for i in range(1,memory+1))/(6-memory)
@lru_cache(None)
def length(m,memory=4):
    return m*cov(0,memory)+2*sum((m-i)*cov(i,memory) for i in range(1,m))
@lru_cache(None)
def shape(h,memory=4):
    r=np.array(h)
    q=np.array([[float(length(abs(x-y),memory)) for x in h] for y in h])
    L=q-2*(r[:,None]-r)**2/9
    def gram(x):return (x[1:,0,None]+x[None,0,1:]-x[1:,1:])/2
    G=gram(q);R=gram(L)
    spec=np.linalg.eigvalsh(G);rl=np.linalg.eigvalsh(R)
    assert spec[0]>1.e-10 and rl[0]<-1e-10<0<1e-10<rl[1]
    grad=-float(r[1:]@np.linalg.solve(R,r[1:]))/9
    assert grad>0
    B=np.vstack([-np.ones(4),np.eye(4)])
    U=B@np.linalg.inv(G)@B.T
    tri=[]
    for i,j in combinations(range(5),2):
        s=tuple(k for k in range(5) if k!=i and k!=j)
        a,b,c=(q[u,v] for u,v in combinations(s,2))
        area=sqrt(4*a*b-(a+b-c)**2)/4
        angle=np.arccos(np.clip(-U[i,j]/sqrt(U[i,i]*U[j,j]),-1,1))
        tri.append((s,area,angle))
    return float(spec[0]),float(rl[1]),float(np.sqrt(np.linalg.det(G))/24),float(np.sqrt(-np.linalg.det(R))/24),grad,tri
def score(w,t,lo,hi,memory):
    # Count each interior hinge once, with only whole stars used.
    reg=shape((0,1,2,3,4),memory)
    H=Counter();F=Counter()
    mins=[100,100];vol=0;rv=0
    for v,p in w.P:
        z=t[v[0]]
        h=tuple(t[a]-z for a in v)
        F[h]+=1
        g=shape(h,memory)
        if z>=lo and z+h[-1]<=hi:
            vol+=g[2];rv+=g[3]
        for ix,area,angle in g[-1]:
            u=v[ix[0]];q=v[ix[2]]
            if t[u]>=lo and t[q]<=hi:
                key=(u,v[ix[1]],q)
                if key not in H:H[key]=2*pi*area
                H[key]-=area*angle
    # Check the nonzero hinges are clear of the cutoffs
    curved=[e for e,v in H.items() if abs(v)>1e-9]
    import math
    action=math.fsum(v for v in H.values() if abs(v)>1e-9)
    return dict(memory=memory,patterns=len(F),minE=min(shape(h,memory)[0] for h in F),minL2=min(shape(h,memory)[1] for h in F),curved=len(curved),extent=[min((t[e[0]] for e in curved),default=None),max((t[e[-1]] for e in curved),default=None)],regge=action,lnW=action*.04593,interiorV4=vol,interiorL4=rv)
def check(w,lo,hi,action=False):
    r=w.verify()
    assert not any(r[k] for k in ['wrong','overfull','holes','bad_order','missing'])
    t=w.ticks()
    # Auxiliary chart. Each old vertex owns slots at r/(1+height).
    # Use determinants with the torus unwrapped from each base.
    xyz=[];raw=[]
    for x,p in w.pts:
        X=x[:3]+(x[3]-sum(x[:3]),)
        raw.append(X)
        xyz.append(tuple(s/(1+h) for s,h in zip(p,w.hs(x))))
    raw=np.array(raw);xyz=np.array(xyz)
    @lru_cache(None)
    def parity(p):return (-1)**sum(p[i]>p[j] for i,j in combinations(I,2))
    mindet=10.;detvol=0.
    for i in range(0,len(w.P),5000):
        f=w.P[i:i+5000]
        ix=np.array([v for v,p in f]);s=np.array([parity(p) for v,p in f])
        d=(raw[ix[:,1:]]-raw[ix[:,0,None]])%w.n
        assert d.max()<=1
        det=np.linalg.det(d+xyz[ix[:,1:]]-xyz[ix[:,0,None]])*s
        mindet=min(mindet,float(det.min()))
        detvol+=det.sum()
    r.update(chart_min=mindet,chart_total_error=float(detvol-24*w.n**3*w.T))
    faces=defaultdict(list)
    for f,p in w.P:
        for j in range(5):faces[f[:j]+f[j+1:]].append(f[j])
    null=folds=boundary_inside=0
    for f,z in faces.items():
        if len(z)!=2:
            if lo<=t[f[0]] and t[f[-1]]<=hi:boundary_inside+=1
            continue
        if t[f[-1]]-t[f[0]]==3:
            a,b=sorted(t[u] for u in z)
            null+=1;folds+=int(not a<t[f[0]]<t[f[-1]]<b)
    r.update(null=null,folds=folds,boundary_inside=boundary_inside)
    del faces
    arrows=Counter(a for a,i in w.arrows)
    r['out']=dict(Counter(arrows[a] for a in t if lo<=t[a]<=hi))
    r['final_pieces']=sum(t[v[0]]==hi for v,p in w.P)
    if action:r['scores']=[score(w,t,lo,hi,m) for m in [4,3]]
    return r
if __name__=='__main__':
    o=(0,0,0,8)
    print([str(length(i)) for i in range(12)])
    for add in [[o,(2,1,3,11)],[o],[o,o],[o,(1,0,0,9)]]:
        w=History(4,36,add)
        print(add,json.dumps(check(w,4,31,True)),flush=True)
