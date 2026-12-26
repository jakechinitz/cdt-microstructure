"""C.8 / H.9a geometry audit, no simulation. Units d=1.
The metric perturbation and fine-hinge reading are candidate extensions.
"""
import math,itertools
from collections import Counter,defaultdict
import numpy as np
from cage_check import flat_raw, Join, maps, m, links,rot
from growth import unpack,share
r=math.sqrt;b=r(2/3);h=r(2)/3
ports=range(4)
wedges=[(j,m(f,i),10+f) for f,i,j in itertools.permutations(ports,3)]
pairs=list(itertools.combinations(range(4),2))
names=['TM','TC','TO','MC','MO','CO']
T=(-.5,0,0);M=(.5,0,0);C=(0,b,0)
default=np.r_[np.ones(4),np.full(6,2/r(3))]
def xyz(t):
    return np.array([T,M,C,(-math.cos(t)/6,b+math.sin(t)/6,h)])
def general(dT,dM):
    x=(dT*dT-dM*dM)/2
    y=(dT*dT+dM*dM+1/3)/(4*b)
    return np.array([T,M,C,(x,y,r(.25-x*x-(y-b)**2))])
def geom(P):
    ds=[];angles=[]
    for i,j in pairs:
        k,l=sorted(set(ports)-{i,j})
        u=P[j]-P[i];p=P[k]-P[i];q=P[l]-P[i]
        length=np.linalg.norm(u)
        A=(u@u)*(p@q)-(u@p)*(u@q)
        B=length*abs(u@np.cross(p,q))
        ds.append(length);angles.append(math.atan2(B,A))
    return np.array(ds),np.array(angles),abs(np.linalg.det(P[1:]-P[0]))/6
D,A,V=geom(xyz(0))
def local(t):
    d,a,v=geom(xyz(t))
    assert np.allclose(d[[0,1,3,5]],D[[0,1,3,5]],atol=1e-13,rtol=0)
    assert abs(v-V)<1e-14
    assert np.allclose(xyz(t),general(d[2],d[4]))
    return 24*d@(A-a)
def mesh():
    raw=flat_raw()
    assert links(raw)==(128,256,0,0,2)
    assert sum(share(*unpack(raw),512))==128
    # 10 boundary corners + 4 face centroids + 1 site per cell.
    J=Join(128*15)
    for z,w in enumerate(raw):
        c,f=divmod(z,4);e,g=divmod(w,12);e+=64
        for u,v in maps[f,g][0]+[(10+f,10+rot[g][f])]:
            J.glue(15*c+u,15*e+v)
    cells=[tuple(J.find(15*c+x) for x in range(15)) for c in range(128)]
    simplices=[(c,(row[i],row[j],row[k],row[14])) for c,row in enumerate(cells) for i,j,k in wedges]
    assert len(set(tuple(sorted(v)) for _,v in simplices))==3072
    faces=Counter(tuple(sorted(t)) for _,tet in simplices for t in itertools.combinations(tet,3))
    assert set(faces.values())=={2}
    nodes={u for _,tet in simplices for u in tet}
    edges={tuple(sorted(x)) for _,tet in simplices for x in itertools.combinations(tet,2)}
    print('global vertices, edges, triangles, tetrahedra',len(nodes),len(edges),len(faces),len(simplices))
    assert len(nodes)-len(edges)+len(faces)-len(simplices)==0
    return simplices
def assembled(mesh,t):
    data=[geom(xyz(0)),geom(xyz(t))]
    lengths={};angles=defaultdict(list);volume=Counter()
    for c,tet in mesh:
        d,a,v=data[c==0]
        volume[c]+=v
        for k,(i,j) in enumerate(pairs):
            edge=tuple(sorted((tet[i],tet[j])))
            assert abs(lengths.setdefault(edge,d[k])-d[k])<1e-12
            angles[edge].append(a[k])
    assert max(abs(vol-8/(3*r(3))) for vol in volume.values())<1.e-13
    delta={e:2*math.pi-math.fsum(w) for e,w in angles.items()}
    L=math.fsum(lengths[e]*v for e,v in delta.items())
    assert abs(L-local(t))<4e-12
    return L,Counter(round(math.degrees(v),7) for v in delta.values() if abs(v)>1.e-10)
def state(u):
    # vary only the ten center-to-corner lengths
    d=default+u;deficits=np.full(10,2*math.pi);volume=0.;value=0.
    cache={}
    for i,j,_ in wedges:
        key=(d[i],d[j])
        if key not in cache:cache[key]=geom(general(*key))
        dt,a,v=cache[key]
        deficits[i]-=a[2];deficits[j]-=a[4]
        volume+=v;value+=dt@(A-a)
    return deficits,volume,value
def hessian():
    # Finite difference the interior deficits and total volume,
    # independently compare the actual second difference of sum l*deficit.
    eps=1e-5;H=[];dv=[]
    for v in np.eye(10):
        f,g=state(eps*v),state(-eps*v)
        H.append((f[0]-g[0])/(2*eps))
        dv.append((f[1]-g[1])/(2*eps))
    H=np.array(H).T;dv=np.array(dv)
    B=np.zeros((4,6))
    for i,j,_ in wedges:B[i,j-4]=1
    exact=np.block([[-15*r(3)/4*np.eye(4),4.5*B],[4.5*B.T,-4*r(3)*np.eye(6)]])
    assert np.max(abs(H-exact))<1e-6
    unit=np.r_[np.full(4,3/r(2)),np.full(6,-4/r(6))]
    assert np.max(abs(dv-unit*b/6))<1e-7
    Q=np.linalg.svd(dv.reshape(1,-1))[2][1:].T
    eig,U=np.linalg.eigh(Q.T@exact@Q)
    print('fixed volume angular-sum Hessian',eig)
    assert abs(eig[-1]-42*r(3)/17)<1.e-7 and eig[-2]<0
    tangent=np.r_[np.full(4,r(6)/18),np.full(6,r(2)/12)]
    assert abs(abs((Q@U[:,-1])@tangent)/np.linalg.norm(tangent)-1)<1.e-8
    # Exact volume correction by Newton steps in the normal direction.
    def corrected(vec):
        v=vec.copy()
        for _ in range(5):
            _,vol,_=state(v)
            v-=(vol-24*V)*dv/(dv@dv)
        _,vol,R=state(v)
        assert abs(vol-24*V)<1e-12
        return R
    errors=[]
    for j,w in enumerate(eig):
        step=1e-4*(Q@U[:,j])
        est=(corrected(step)+corrected(-step)-2*state(np.zeros(10))[2])/1e-8
        errors.append(abs(est-w))
    print('max direct second derivative error',max(errors))
    assert max(errors)<2e-5
if __name__=='__main__':
    S=mesh()
    print('flat tetrahedron edges',names,D,'angles',np.degrees(A),'cage volume',24*V)
    for t in [0,.1,-.1]:
        R,hist=assembled(S,t)
        print('t',t,'changed deficit degrees and multiplicities',hist,'sum l*deficit',R,'conditional bits/tick',R*1.0731/2.7657/(2*math.pi))
    assert abs(local(.001)*1e6-7*r(3)/36)<1e-6
    print('R quadratic coefficient',7*r(3)/36)
    hessian()
