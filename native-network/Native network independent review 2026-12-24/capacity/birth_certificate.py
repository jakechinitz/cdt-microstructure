"""Round to rational coordinates in an orthogonal frame. Exact oriented-volume
and gluing certificate, then verify lengths and Regge equations separately.
Usage: python -B birth_certificate.py . No optimization needed."""
from verify_birth import *
from itertools import permutations
from fractions import Fraction as Q
import csv
from math import sqrt
from collections import Counter
frame=np.array([sqrt(2)/3,sqrt(2/3),1/6,1.])
N=3000
def getfit():
    p=Path('birth_coordinates.csv')
    if not p.exists():
        z=np.rint(np.load('birth_fit.npy')/frame*N).astype(int)
        with p.open('x',newline='') as f:
            w=csv.writer(f);w.writerow(['vertex','x','y','z','time'])
            w.writerows([[j,*v] for j,v in enumerate(z)])
    vals=np.loadtxt(p,dtype=np.int64,skiprows=1,delimiter=',')
    assert np.array_equal(vals[:,0],np.arange(102))
    return vals[:,1:]
def exactdet(B):
    B=B.astype(object)
    n=B.shape[-1]
    out=np.zeros(len(B),dtype=object)
    for p in permutations(range(n)):
        signp=(-1)**sum(p[i]>p[j] for i,j in combinations(range(n),2))
        out+=signp*np.prod(B[:,np.arange(n),p],axis=1)
    return out
def cert(z):
    Z=z.astype(object);I=sign.astype(int).astype(object)
    assert np.array_equal(z[rim],np.array([[-1,-1,-1,0],[-2,0,1,0],[-1,1,-1,0],[1,1,1,0],[2,0,-1,0],[1,-1,1,0]])*N)
    assert np.array_equal(z[20],[0]*4)
    assert np.array_equal(z[np.array(rim)+51],z[rim]+[0,0,0,N])
    assert np.array_equal(z[71],[0,0,21*N//10,N]) and np.array_equal(z[101],[0,0,-21*N//10,N])
    assert (z[51:,3]==N).all()
    assert np.all((np.delete(z[:51,3],rim+[20])>0)&(np.delete(z[:51,3],rim+[20])<N))
    vol=-I*exactdet(Z[c[:,1:]]-Z[c[:,0,None]])
    print('positive integer 4-determinants',sum(vol>0),'of',len(vol),'min',min(vol),'max',max(vol))
    assert min(vol)>0
    boundary=Counter(tuple(sorted(r)) for t in c for r in combinations(t,4))
    assert set(boundary.values())=={1,2}
    outer={r for r,v in boundary.items() if v==1}
    upper={r for r in outer if min(r)>=51}
    side=outer-upper
    expected=set()
    for l,r in zip(rim,rim[1:]+rim[:1]):
        a,b=sorted((l,r))
        for m in [71,101]:
            lo=[a,b,20];hi=[a+51,b+51,m]
            for j in range(3):expected.add(tuple(sorted(lo[:j+1]+hi[j:])))
    assert side==expected and len(upper)==240
    top=c[:960:4,1:]
    assert {tuple(sorted(t)) for t in top}==upper
    topvolume=-I[:960:4]*exactdet(Z[top[:,1:],:3]-Z[top[:,0,None],:3])
    if max(topvolume)<0:topvolume=-topvolume
    assert min(topvolume)>0
    # Frame determinant divided by V_site = 1/24. Spatial volume includes
    # another factor 1/6, spacetime volume a factor 1/24.
    print('boundary side and top tetrahedra',len(side),len(upper))
    print('patch four-volume in units of V_site * height',Q(sum(vol),576*N**4))
    print('top three-volume in units of V_site',Q(sum(topvolume),144*N**3))
    # The prism splits use the face center last, giving a half-width
    # k*min(t,lambda_center) at each point of a seam triangle.
    assert Q(sum(vol),576*N**4)==Q(21,80)
    assert Q(sum(topvolume),144*N**3)==Q(7,20)
    # Translation of the interior apex. Nothing on either boundary moves.
    slack=[]
    for j in range(4):
        U=Z.copy();U[50,j]+=1
        C=c[960:]
        change=-I[960:]*exactdet(U[C[:,1:]]-U[C[:,0,None]])-vol[960:]
        slack.append(min(Q(u,abs(v)) for u,v in zip(vol[960:],change) if v))
    print('open +/- apex displacements allowed individually in lattice units',*[float(x) for x in slack])
    return vol
def spatial_test(a,l):
    from itertools import combinations
    T=a.c[(a.c<1000).sum(axis=1)==1]
    T=T[np.any(T>=2000,axis=1)]
    T=T[T>=2000].reshape(-1,4)
    D=np.zeros((len(T),4,4))
    ij=list(combinations(range(4),2))
    for i,j in ij:
        D[:,i,j]=D[:,j,i]=[l[a.ids[tuple(sorted([t[i],t[j]]))]] for t in T]
    G=(D[:,:3,3,None]+D[:,None,3,:3]-D[:,:3,:3])/2
    A=np.vstack((np.eye(3),-np.ones(3)))
    M=A@np.linalg.inv(G)@A.T
    inside=Counter()
    for i,j in ij:
        p,q=sorted(set(range(4))-{i,j})
        ang=np.arccos(-M[:,p,q]/np.sqrt(M[:,p,p]*M[:,q,q]))/(2*np.pi)
        for t,z in zip(T,ang):inside[tuple(sorted((t[i],t[j])))]+=z
    err=max(abs(val-1) for val in inside.values())
    print('outgoing spatial hinges incl auxiliary',len(inside),'max deficit, turns',err)
    assert err<1e-9
    # Measure the surface area of each original six-triangle face.
    areas=defaultdict(float)
    for t in T:
        a1,b1,f,center=t
        if center<2040 or center>=2050:continue
        x,y,z=[l[a.ids[tuple(sorted(e))]] for e in [(a1,b1),(a1,f),(b1,f)]]
        areas[f]+=np.sqrt(4*x*y-(x+y-z)**2)/4
    for k in areas:
        if k not in [3026,3027]:areas[k]/=2
    assert len(areas)==21
    print('pocket internal face areas min/max, two banks, regular area',
          min(areas[j] for j in areas if j<2900),max(areas[j] for j in areas if j<2900),
          areas[3026],areas[3027],np.sqrt(6))
def times(Y):
    pts=[i for i in range(50) if i!=20]
    starts=Y[pts+[20,20]]
    ends=Y[[i+51 for i in pts]+[71,101]]
    v=np.linalg.norm((ends-starts)[:,:3],axis=1)/(1-starts[:,3])
    B=Y[tet[:,1:]]-Y[tet[:,0,None]]
    upper=1/np.linalg.norm(np.linalg.solve(B[:,:,:3],B[:,:,3,None]),axis=1).max()
    print('time scaling, timelike tracked struts requires >',v.max(),
          'all 240 cap boundary tetrahedra spacelike requires <',upper)
    assert upper<v.max()
if __name__=='__main__':
    z=getfit()
    cert(z)
    Y=z/N*frame
    a=Assembly()
    l=check(a,Y)
    spatial_test(a,l)
    times(Y)
    P=Path('certified_birth.npz')
    if not P.exists():np.savez_compressed(P,vertices=z,frame=frame,denominator=N,patch_simplices=c,squared_lengths=l,edge_ids=np.array(a.keys),simplices=a.c)
