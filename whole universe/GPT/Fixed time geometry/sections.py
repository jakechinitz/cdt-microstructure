from validate import *
from scipy.sparse.csgraph import connected_components,shortest_path
from scipy.spatial import ConvexHull
from itertools import combinations
def angles(P):
    N=np.vstack((-np.ones((1,P.shape[1])),np.eye(P.shape[1])))
    A=N@P@N.T
    m=np.diagonal(A,axis1=1,axis2=2)
    assert m.min()>-1e-8
    s=np.sqrt(np.maximum(1e-27,m))
    return np.arccos(np.clip(-A/(s[:,:,None]*s[:,None,:]),-1,1))
def curvature(V,h):
    A=np.array([length*(2*np.pi-theta) for length,theta in h.values()])
    R=(V/(2*np.pi**2))**(1/3)
    return dict(K=A.sum(),Kround=A.sum()*R**2/(3*V),Kabs=np.abs(A).sum()*R**2/(3*V),negative=np.mean(A< -1e-7))
def hull(n):
    z=np.random.default_rng(579).normal(size=(n,4));z/=np.linalg.norm(z,axis=1)[:,None]
    F=ConvexHull(z).simplices
    d=z[F[:,1:]]-z[F[:,0,None]];G=d@d.transpose(0,2,1)
    a=angles(np.linalg.inv(G))
    V=np.sqrt(np.linalg.det(G)).sum()/6;h={}
    for f,t in zip(F,a):
        for i,j in combinations(range(4),2):
            u,v=sorted(f[k] for k in range(4) if k!=i and k!=j)
            if (u,v) not in h:h[u,v]=[np.linalg.norm(z[u]-z[v]),0]
            h[u,v][1]+=t[i,j]
    return dict(n=n,volume=V,**curvature(V,h))
eye=np.eye(5)
def section(p,t,G,theta,phase,control=False):
    # Intersect the actual Lorentzian simplices by a piecewise affine level.
    # A simplex narrower than 1 turn is crossed at most once.
    u=phase+np.ceil(t.min(1)-phase)
    ids=np.flatnonzero(t.max(1)>u)
    n=len(ids);assert n>0
    faces={};h={};load=defaultdict(float);r=[];c=[];vols=[]
    for k,a in enumerate(ids):
        vals=t[a]-u[a];s=p[a]
        assert min(abs(vals))>1e-12
        L=np.flatnonzero(vals<0).tolist();H=np.flatnonzero(vals>0).tolist()
        if len(L)>len(H):L,H=H,L
        key=[];P=[];bounds=[]
        for x in L:
            for y in H:
                key.append(tuple(sorted((s[x],s[y]))))
                P.append((vals[y]*eye[x,1:]-vals[x]*eye[y,1:])/(vals[y]-vals[x]))
                bounds.append((x,y))
        pts=np.array(P)
        ii=([[0,1,2,3]] if len(L)==1 else [[0,1,2,5],[0,1,4,5],[0,3,4,5]])
        tet=pts[ii];D=tet[:,1:]-tet[:,0,None]
        det=np.linalg.det(D@G[a]@D.transpose(0,2,1))
        assert det.min()>-1e-11
        vol=np.sqrt(np.maximum(det,0)).sum()/6
        vols.append(vol)
        for e in key:load[e]+=vol
        # Section polygon faces are inherited from tetrahedral walls.
        for i in range(5):
            zz=[b for b,uv in enumerate(bounds) if i not in uv]
            if len(zz)<3:continue
            f=tuple(sorted(key[b] for b in zz))
            if f in faces:
                other=faces.pop(f);r.extend([other,k]);c.extend([k,other])
            else:faces[f]=k
        # Every crossed triangle supplies one edge in the 3D section.
        for i,j in combinations(range(5),2):
            zz=[b for b,uv in enumerate(bounds) if i not in uv and j not in uv]
            if not zz:continue
            b,d=zz;E=tuple(sorted((key[b],key[d])))
            vv=pts[b]-pts[d];length=math.sqrt(max(0,vv@G[a]@vv))
            if E not in h:h[E]=[length,0.]
            assert abs(h[E][0]-length)<1e-7
            h[E][1]+=theta[a,i,j]
    assert not faces and len(load)-len(h)+len(r)//2-n==0
    A=sp.csr_matrix((np.ones(len(r)),(r,c)),shape=(n,n))
    nc,labels=connected_components(A)
    V=sum(vols);mass=np.bincount(labels,weights=vols)
    if nc==1:
        # Uniform cut-cell pairs, unweighted hops across shared polygon faces.
        dist=shortest_path(A,method='D',unweighted=True)
        mean=dist.sum()/n/(n-1);med=np.median(dist[~np.eye(n,dtype=bool)])
    else:mean=med=np.nan
    return dict(phase=phase,cells=n,vertices=len(load),components=nc,largest=mass.max()/V,volume=V,peak=max(load.values())/V,mean_hops=mean,median_hops=med,**curvature(V,h))
def run(stem,kind='time',phases=None):
    p,sg,f,G,H=mesh(stem)
    t=np.load(stem+'_'+kind+'.npy')
    assert np.ptp(t,axis=1).max()<1
    g=t[:,1:]-t[:,0,None];v=np.einsum('nij,nj->ni',H,g)
    r=(v*g).sum(1);assert r.max()<0.
    assert (t[:,None,:]-t[:,:,None])[sg==1].min()>0
    P=H-v[:,:,None]*v[:,None,:]/r[:,None,None]
    theta=angles(P)
    if phases is None:phases=(np.arange(20)+.38196601125)/20
    return [dict(stem=stem,clock=kind,**section(p,t,G,theta,a)) for a in phases]
if __name__=='__main__':
    a=run('u512_thin_1200_0_0',phases=[.0000001])[0]
    v=5*np.sqrt(2)/12;k=10*(2*np.pi-3*np.arccos(1/3))
    print('reference near seed',v,k,a,flush=True)
    assert abs(a['volume']/v-1)<1e-4 and abs(a['K']/k-1)<1e-4
    control=[hull(n) for n in [20,80,320,1280]]
    print('hull volume and K ratio',[(x['volume'],x['Kround']) for x in control],flush=True)
    assert abs(control[-1]['Kround']-1)<.02
    save('hulls.csv',control)
    with open('sections.csv','x',newline='') as f:
        w=None
        for stem in frames():
            for clock in ['time','alt']:
                rows=run(stem,clock)
                if not w:
                    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader()
                w.writerows(rows);f.flush()
            print(stem,flush=True)
