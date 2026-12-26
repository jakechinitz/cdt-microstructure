"""Shared fan shape on a six-ring. Candidate PL extension, no new graph proposals."""
from metric_cage import *
from cage_check import flat_raw,m
from odd_homology import circuits
from scipy.optimize import root
def point(dT,dM,s):
    x=(dT*dT-dM*dM)/2
    y=(dT*dT+dM*dM+1/3+2*s*s-4*x*s)/(4*b)
    z=r(.25-(x-s)**2-(y-b)**2)
    return np.array([T,M,(s,b,0),(x,y,z)])
def volume_gradient(dt,dm,s):
    P=point(dt,dm,s)
    x,y,z=P[3]
    dx=np.array([dt,-dm])
    dy=(np.array([dt,dm])-2*s*dx)/(2*b)
    return -b*((x-s)*dx+(y-b)*dy)/(6*z)
def radial(y,s):
    d=default+y[:10]
    g=np.full(10,2*math.pi);u=np.zeros(10);vol=0;cache={}
    for i,j,k in wedges:
        key=(d[i],d[j],s[k-10])
        if key not in cache:cache[key]=(*geom(point(*key)),*volume_gradient(*key))
        _,a,v,di,dj=cache[key]
        g[i]-=a[2];g[j]-=a[4];vol+=v
        u[i]+=di;u[j]+=dj
    return np.r_[g+y[10]*u,vol-24*V]
def solve(s):
    y=np.zeros(11)
    for i in ports:y[i]=3*s[i]-9/14*sum(s)
    for i,j in itertools.combinations(ports,2):
        y[m(i,j)]=r(3)*(19/28*sum(s)-1.5*(s[i]+s[j]))
    y[-1]=-27/14*sum(s)
    ans=root(radial,y,args=(s,),tol=1e-11)
    assert max(abs(radial(ans.x,s)))<1e-10
    return default+ans.x[:10]
def evaluate(S,f,flow,amp):
    inputs={}
    for ix,value in flow.items():
        a,p=divmod(ix,4)
        u=64+f[ix]//12
        for c,sign in [(a,1),(u,-1)]:
            inputs.setdefault(c,np.zeros(4))[p]=sign*value*amp
    solution={c:solve(s) for c,s in inputs.items()}
    lengths={};angles=defaultdict(list);vols=Counter()
    base=geom(xyz(0));old=set();cache={}
    for ix,(c,tet) in enumerate(S):
        i,j,k=wedges[ix%24]
        if c in inputs:
            d=solution[c];s=inputs[c][k-10];key=d[i],d[j],s
            if key not in cache:cache[key]=geom(point(*key))
            ds,ang,v=cache[key]
        else:ds,ang,v=base
        assert abs(ds[0]-1)<1e-13 and abs(ds[5]-.5)<1e-13
        assert abs((ds[1]**2-(.5+(ds[1]**2-ds[3]**2)/2)**2)-b*b)<1.e-12
        vols[c]+=v
        for z,(u,w) in enumerate(pairs):
            e=tuple(sorted((tet[u],tet[w])))
            if z==0:old.add(e)
            assert abs(lengths.setdefault(e,ds[z])-ds[z])<1e-12
            angles[e].append(ang[z])
    err=max(abs(vol-24*V) for vol in vols.values())
    assert err<1.e-10 and len(old)==256
    delta={e:2*math.pi-math.fsum(w) for e,w in angles.items()}
    R=math.fsum(lengths[e]*v for e,v in delta.items())
    return np.array([len(inputs),err,R,max(abs(delta[e]) for e in old),max(map(abs,delta.values()))])
if __name__=='__main__':
    S=mesh();f=flat_raw()
    ring=circuits(f)[0]
    assert len(ring)==6
    print('A port indices with signs',sorted(ring.items()))
    for name,flow in [('ring',ring),('one face',{0:1})]:
        print(name,'amplitude, changed cages, max volume error, R, max old deficit, max all deficit (radians)')
        for e in [.01,.005,.0025,.00125]:
            z=evaluate(S,f,flow,e)
            print(e,*[format(x,'.10g') for x in z])
        expected=0 if name=='ring' else 9*r(3)/28
        assert abs(z[2]/e**2-expected)<.01
