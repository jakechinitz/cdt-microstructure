from meshes import *
from functools import lru_cache
from scipy.special import ive
from scipy.linalg import eigvalsh
import scipy.sparse as sp
@lru_cache(None)
def geometry(m,a,b):
    # m far-time vertices in a shared facet. Opposite vertices have colors a,b.
    # Pure facet has one opposite vertex on each side of that time.
    col=(np.arange(4)<m).astype(int)
    D=np.where(col[:,None]==col[None,:],1.,19.)
    np.fill_diagonal(D,0)
    G=(D[1:,0,None]+D[None,0,1:]-D[1:,1:])/2
    A=np.sqrt(np.linalg.det(G))/6
    def tip(t):
        ds=np.where(col==t,1.,19.)
        coords=np.linalg.solve(G,(np.diag(G)+ds[0]-ds[1:])/2)
        h=np.sqrt(ds[0]-coords@G@coords)
        return coords,h
    f,h=tip(a);g,l=tip(b)
    dist=np.sqrt((f-g)@G@(f-g)+(h+l)**2)/5
    return A*h/4,A*l/4,A/dist

def weights(k,high,ij,nb):
    n=len(k);left,right=ij.T;i,j=left//5,right//5
    a,b=high.ravel()[left],high.ravel()[right]
    m=k[i]-a
    w=np.empty(len(i));mass=np.zeros(n)
    code=4*m+2*a+b
    for z in np.unique(code):
        sub=code==z;u=int(z)//4
        if u in (0,4):
            va,vb,c=geometry(0,1,1)
        else:
            va,vb,c=geometry(u,int(z)//2%2,int(z)%2)
        mass[i[sub]]=va;mass[j[sub]]=vb;w[sub]=c
    assert mass.min()>0 and np.allclose(mass,np.where((k==1)|(k==4),geometry(0,1,1)[0],geometry(2,0,0)[0]))
    mass/=mass.mean()
    w*=n/(2*w.sum())
    data=np.empty(5*n);data[left]=data[right]=w
    W=csr_matrix((data,nb.ravel(),np.arange(0,5*n+1,5)),shape=(n,n))
    return mass,W
def convert(G,mass):
    rate=np.asarray(G.sum(axis=1)).ravel()/mass
    assert abs(rate@mass/len(mass)-1)<1.e-9
    rho=float(rate.max())
    d=sp.diags(mass**(-.5))
    return ((d@G@d)/rho+sp.diags(1-rate/rho)).tocsr(),rho
def coeff(t):
    k=int(np.ceil(8*np.sqrt(t)+24))
    c=ive(np.arange(k+1),t)*2;c[0]*=.5
    assert abs(c.sum()-1)<1.e-10
    return c

def low(S,rho,mass,labels,rng):
    n=S.shape[0];root=np.sqrt(mass)
    T=csr_matrix((root/np.sqrt(np.bincount(labels,weights=mass)[labels]),(np.arange(n),labels)),shape=(n,labels.max()+1))
    B=T.T.tocsr()
    def project(x):
        x[:,:2]-=root[:,None]*((root@x[:,:2])/n)
        x[:,2:]-=T@(B@x[:,2:])
        return x
    c=coeff(rho*3*np.sqrt(n))
    a=project(rng.standard_normal((n,4)))
    b=project(S@a)
    r=c[0]*a+c[1]*b
    for z in c[2:]:
        a,b=b,project(2*(S@b)-a)
        r+=z*b
    return project(r)/root[:,None]

def cutsearch(values,labels,mass,G):
    n=len(mass);K=int(labels.max())+1
    w=sp.triu(G,k=1).tocsr()
    w.sort_indices()
    a,b=w.nonzero()
    assert (w.indices==b).all()
    w=w.data
    vol=np.bincount(labels,weights=mass)
    best={}
    def assess(key,take):
        m=mass@take
        if not n/3-1.e-7<=m<=2*n/3+1.e-7:return
        c=w[take[a]!=take[b]].sum()
        if key in best and c>=best[key][0]:return
        u=take.astype(float)-m/n
        var=u@(u*mass)
        time=np.sum(np.bincount(labels,weights=u*mass)**2/vol)/var
        best[key]=(c,u*np.sqrt(mass/var),float(time),float(min(m,n-m)/n))
    for start in range(K):
        m=0
        for j in range(K-1):
            m+=vol[(start+j)%K]
            if m>2*n/3:break
            if m>=n/3:assess('time',(labels-start)%K<=j)
    for i in range(4):
        order=np.argsort(values[:,i]);rank=np.empty(n,int);rank[order]=np.arange(n)
        part=np.cumsum(mass[order])
        earlier=rank[a]<rank[b]
        dw=np.bincount(a,weights=np.where(earlier,w,-w),minlength=n)-np.bincount(b,weights=np.where(earlier,w,-w),minlength=n)
        cut=np.cumsum(dw[order])
        cut[(part<n/3)|(part>2*n/3)]=np.inf
        p=np.argmin(cut)
        assess('free',rank<=p)
        assert abs(cut[p]-best['free'][0])<1.e-6 or best['free'][0]<cut[p]
        if i>=2:
            take=np.zeros(n,bool)
            for j in range(K):
                ids=order[labels[order]==j]
                pick=np.argmin(abs(np.cumsum(mass[ids])-vol[j]/2))+1
                take[ids[:pick]]=True
            assess('cross',take)
    # Include both constrained partitions among the candidates for the unrestricted search.
    for key in ['time','cross']:
        if key in best and best[key][0]<best['free'][0]:best['free']=best[key]
    rows={};signals=[]
    for key in ['time','free','cross']:
        c,u,t,f=best[key]
        signals.append(u)
        rows.update({key+'_cut':c,key+'_area':5*c/n**.75,key+'_time':t,key+'_small':f})
    return rows,np.column_stack(signals)

def heat(S,rho,U,rng,nt=16):
    # Hutchinson trace and exact quadratic forms via Chebyshev moments.
    n=S.shape[0];times=2.**np.arange(2,10)
    cs=[coeff(t*rho) for t in [*times,np.sqrt(n)]]
    L=max(map(len,cs));coeffs=np.zeros((len(cs),L))
    for j,c in enumerate(cs):coeffs[j,:len(c)]=c
    a=np.empty((n,nt+U.shape[1]))
    a[:,:nt]=2*rng.integers(0,2,(n,nt),dtype=np.int8)-1
    a[:,nt:]=U
    moments=np.empty((L,a.shape[1]))
    dot=lambda x,y:np.einsum('ij,ij->j',x,y)
    moments[0]=dot(a,a)
    b=S@a;moments[1]=dot(a,b)
    for j in range(1,(L+1)//2):
        moments[2*j]=2*dot(b,b)-moments[0]
        if 2*j+1>=L:break
        a,b=b,2*(S@b)-a
        moments[2*j+1]=2*dot(a,b)-moments[1]
    heat=coeffs@moments
    tr=heat[:-1,:nt];avg=tr.mean(axis=1)
    assert tr.min()>0 and np.all(np.diff(avg)<0)
    slopes=-2*np.diff(np.log2(avg))
    fluct=tr/avg[:,None]
    ds=2/np.log(2)*np.diff(fluct,axis=0).std(axis=1,ddof=1)/np.sqrt(nt)
    data={k+'_ac':float(ac) for k,ac in zip(['time','free','cross'],heat[-1,nt:])}
    for t,trace in zip(times,avg):data['tr%d'%t]=trace
    for t,sl,err in zip(times,slopes,ds):
        data['ds%d'%t]=sl;data['se%d'%t]=err
    ok=(times[:-1]>=16)&(avg[1:]>=10)&(abs(slopes-4)<=.5)
    data['window']=int(np.any(ok[1:]&ok[:-1]))
    return data
