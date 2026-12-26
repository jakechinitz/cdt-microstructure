"""Two finite matched fillings of the same exterior. Direct sum over the affected star.
Coordinates use the original ordered-chain basis. All angular differences use both
fillings, so unchanged wedges outside this patch cancel exactly."""
from patch_angles import lift_matrix
from patch_exact import *
import math
z=s.symbols('z0:4')
base=np.array([sum(bits(m))-sum(bits(m))**2/6 for m in range(16)])
def support():
    L=lift_matrix(z)[:,modes.index((0,1))]
    return {(u,d):a for d,f in enumerate(L,1) for u,a in s.Poly(f,*z).terms() if a}
def make_patch(edges):
    # Every chain containing a changed edge. The upper endpoint is x.
    block=set()
    for (x,d) in edges:
        for p in orders:
            path=paths(p)
            for i,j in pairs:
                if path[i]^path[j]==d:
                    block.add((tuple(a-b for a,b in zip(x,bits(path[j]))),p))
    faces=Counter();data=[]
    for low,p in sorted(block):
        path=paths(p)
        X=[tuple(a+b for a,b in zip(low,bits(v))) for v in path]
        keys={(i,j):(X[j],path[i]^path[j]) for i,j in pairs}
        fac=[tuple(X[l] for l in corners if l!=i) for i in corners]
        faces.update(fac)
        tri=[tuple(X[v] for v in corners if v!=i and v!=j) for i,j in pairs]
        data.append((keys,tri,X))
    assert set(faces.values())=={1,2}
    changed={(tuple(a-b for a,b in zip(x,bits(d))),x) for x,d in edges}
    for f,n in faces.items():
        if n==1:assert not changed.intersection(combinations(f,2))
    assert len(block)==sum(1 for k,t,x in data if any(a in edges for a in k.values()))
    print('edge changes',edges)
    print('affected edges, cubes, simplices, internal/boundary tetrahedra',len(edges),len({x for x,p in block}),len(block),Counter(faces.values()))
    X=set(v for _,_,V in data for v in V)
    print('vertices and tick interval',len(X),min(map(sum,X)),max(map(sum,X)))
    return data
N=np.vstack((-np.ones(4),np.eye(4)))
def metrics(data,edges,t):
    sq=np.zeros((len(data),5,5))
    for n,(keys,tri,X) in enumerate(data):
        for (i,j),e in keys.items():
            sq[n,i,j]=sq[n,j,i]=base[e[1]]+t*float(edges.get(e,0))
    gram=(sq[:,0,1:,None]+sq[:,None,0,1:]-sq[:,1:,1:])/2
    assert np.linalg.eigvalsh(gram).min()>0
    volume=np.sqrt(np.linalg.det(gram))/24
    U=N@np.linalg.inv(gram)@N.T
    out={}
    for l,(i,j) in enumerate(pairs):
        theta=np.arccos(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]))
        a,b,c=[v for v in corners if v not in (i,j)]
        area=np.sqrt(sq[:,a,b]*sq[:,b,c]-((sq[:,a,b]+sq[:,b,c]-sq[:,a,c])/2)**2)/2
        for n,(keys,tri,X) in enumerate(data):
            A,ang=out.setdefault(tri[l],(area[n],[]))
            assert abs(A-area[n])<2e-14
            ang.append(theta[n])
    return out,volume
def counts(A):
    y=100*A
    if abs(y-round(y))<1e-11:y=round(y)
    n=2*math.floor(y/2)
    return n,(y-n)/2
def check(data,M):
    f=set(tuple(f) for _,_,X in data for f in combinations(X,4))
    for tet in f:
        lo=[counts(M[h][0])[0] for h in combinations(tet,3)]
        assert all(x+2<sum(lo)-x for x in lo)
def rotation(n,p,basis):
    # Product of adjacent rotations. First carry lowest slot to n, then split.
    U=np.eye(len(basis))
    for k in range(basis.index(n)+1):
        x=p if k==basis.index(n) else 1
        a=math.sqrt(1-x);b=math.sqrt(x)
        U[k:k+2]=np.array([[a,-b],[b,a]])@U[k:k+2]
    return U
def event(data,edges,t):
    ref,V=metrics(data,edges,0)
    m,W=metrics(data,edges,t)
    check(data,ref);check(data,m)
    b=math.log(2)/(2*math.pi)
    c=Counter();logs=[];sharp=[];echo=0;changed=set()
    for h,(A,ang) in sorted(m.items()):
        B,old=ref[h]
        d=math.fsum(x-y for x,y in zip(old,ang))
        n,p=counts(A);j,u=counts(B)
        logs.append(b*n*d+math.log1p(p*math.expm1(2*b*d)))
        sharp.append(b*100*A*d)
        if abs(d)>1e-12:c['angle']+=1
        if abs(A-B)>1e-12:
            c['area']+=1;changed.add(h)
            a,b1,c1=h
            i=sum(b1)-sum(a);k=sum(c1)-sum(b1)
            assert len(ang)==math.factorial(i)*math.factorial(k)*math.factorial(4-i-k)*(5-i-k)
            if n!=j:c['lower_sector']+=1
            slots=list(range(min(n,j),max(n,j)+3,2))
            U=rotation(j,u,slots);Z=rotation(n,p,slots)
            R=Z@U.T
            echo=max(echo,np.max(abs(R@U[:,0]-Z[:,0])),np.max(abs(R.T@Z[:,0]-U[:,0])))
        if abs(d)>1e-12 and abs(A-B)>1e-12:c['both']+=1
    print('amplitude',t,'touched triangles',len(m),dict(c))
    print('log W (packet, continuous)',math.fsum(logs),math.fsum(sharp),'delta V',math.fsum(W-V))
    print('max tick span of changed edges',max(sum(bits(d)) for x,d in edges))
    print('max forward and inverse register error',echo)
    assert echo<2e-14
    assert c['angle'] and c['area'] and math.isfinite(math.fsum(logs))
    return math.fsum(logs),math.fsum(sharp)
if __name__=='__main__':
    E=support()
    D=make_patch(E)
    for t in (.01,-.01,.001): event(D,E,t)
