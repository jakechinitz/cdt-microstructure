import numpy as np,itertools,collections,time,sys
from scipy.spatial import Delaunay
t0=time.time();n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);E=np.c_[n3,np.ones(4)/3];e=np.eye(4,dtype=int)
def events(R,c):
    r=range(-9,10);V=np.array(list(itertools.product(r,repeat=4)));return V[np.linalg.norm((V-c)@E,axis=1)<R]
def solid(X,f,lo,m,q=10): # signed solid angle (total jump 1) of the patch: layer f between lo[f] and lo[f]+1, cells lo..lo+m in the other three
    o=[x for x in range(4) if x!=f];g=(np.arange(m*q)+.5)/q-.5;Y=np.array(list(itertools.product(g,repeat=3)));P=np.zeros((len(Y),4));P[:,o]=Y;P+=lo;P[:,f]=lo[f]+.5
    P=P@E;dA=np.sqrt(np.linalg.det(E[o]@E[o].T))/q**3;N=np.linalg.svd(E[o])[2][3];N*=np.sign(N@E[f]);out=np.zeros(len(X))
    for a in range(0,len(X),400):
        d=X[a:a+400,None]-P[None];out[a:a+400]=((d@N)/((d**2).sum(2))**2).sum(1)*dA/(2*np.pi**2)
    return out
def build(f,g,h,m,R=4.3,amp=1.,spring=True):
    x=[g,h][m-1] if m else g;o=[y for y in range(4) if y not in (f,x)];cen=np.zeros(4);cen[f]=.5;cen[x]=-.5
    V=events(R,cen);X0=V@E;b=-e[g]
    Q=np.linalg.svd(E[o])[2][2:];c=Q@E[x];c/=np.linalg.norm(c);d=np.array([-c[1],c[0]]);d*=np.sign(d@(Q@E[f]));Y=(X0-cen@E)@Q.T;th=np.mod(np.arctan2(Y@d,Y@c),2*np.pi);Om=.5-th/2/np.pi
    X=X0+Om[:,None]*(b@E)[None];ix={tuple(v):i for i,v in enumerate(V)};inD=lambda v:v[f]==0 and v[x]>=0
    out={}
    for i,v in enumerate(V):
        for k in range(4):
            w=v+e[k]-(b if (k==f and inD(v)) else 0);j=ix.get(tuple(w));out[i,k]=j
    rad=np.linalg.norm(X0-cen@E,axis=1)
    if spring and m:
        import scipy.sparse as sp;from scipy.sparse.linalg import spsolve
        fix=rad>R-1.0;L=[(i,k,j) for (i,k),j in out.items() if j is not None];I=np.array([a[0] for a in L]);J=np.array([a[2] for a in L]);K=np.array([a[1] for a in L]);q=np.arange(len(L));n=len(V)
        D=sp.csr_matrix((np.r_[np.ones(len(L)),-np.ones(len(L))],(np.r_[q,q],np.r_[J,I])),shape=(len(L),n));fr=~fix;A=D[:,fr];rhs=E[K]-D[:,fix]@X[fix];X=X.copy()
        from scipy.sparse.linalg import cg
        M=(A.T@A).tocsr()
        for c in range(4): X[fr,c]=cg(M,A.T@rhs[:,c],x0=X[fr,c],rtol=1e-10)[0]
        r=np.linalg.norm(D@X-E[K],axis=1);build.strain=r.max()
    T=Delaunay(X).simplices
    return V,X,T,out,rad,R
def test(f,g,h,m,verbose=True,**kw):
    V,X,T,out,rad,R=build(f,g,h,m,**kw);tick=V.sum(1);good=rad<R-2.0
    T=T[good[T].any(1)];T=np.take_along_axis(T,np.argsort(tick[T],1,kind='stable'),1)
    ed=set()
    for i in range(5):
        for j in range(i+1,5): ed.update(map(tuple,np.sort(T[:,[i,j]],1)))
    miss=[(i,k) for (i,k),j in out.items() if good[i] and (j is None or tuple(sorted((i,j))) not in ed)]
    ins=collections.Counter(j for (i,k),j in out.items() if j is not None);inn=collections.Counter(ins[i] for i in np.nonzero(rad<R-2.0)[0])
    core=T[good[T].all(1)];tt=tick[core]-tick[core][:,:1];pat=collections.Counter(map(tuple,tt))
    fa=collections.Counter()
    for i in range(5): fa.update(map(tuple,np.sort(np.delete(T,i,1),1)))
    bad=sum(1 for q,c in fa.items() if c!=2 and all(rad[list(q)]<R-2.0))
    # fewest-links displacement
    nb=[[(out[i,k],k) for k in range(4) if out[i,k] is not None] for i in range(len(V))]
    memo={}
    def disp(a):
        if a in memo: return memo[a]
        res={a:{(0,0,0,0)}};fr={a:{(0,0,0,0)}}
        for d in range(5):
            new=collections.defaultdict(set)
            for x,S in fr.items():
                for y,k in nb[x]:
                    if y in res: continue
                    for s in S: z=list(s);z[k]+=1;new[y].add(tuple(z))
            res.update(new);fr=new
        memo[a]=res;return res
    prv=collections.defaultdict(list)
    for i in range(len(V)):
        for y,k in nb[i]: prv[y].append((i,k))
    tw={}
    def two(a,b):
        fr={a:{(0,0,0,0)}};seen={a}
        for d in range(7):
            new=collections.defaultdict(set)
            for x,S in fr.items():
                for sg,l in ((1,nb[x]),(-1,prv[x])):
                    for y,k in l:
                        if y in seen: continue
                        for s in S: z=list(s);z[k]+=sg;new[y].add(tuple(z))
            if b in new: return new[b]
            seen.update(new);fr=new
    back=set();real=0;nop=collections.Counter();un=0;badim=badre=0;small=9;L={}
    ways={}
    def W(a,b):
        if (a,b) not in ways:
            r=disp(a).get(b)
            if r is None: r=two(a,b);back.add((a,b))
            ways[a,b]=[np.array(q) for q in sorted(r)]
        return ways[a,b]
    res=collections.OrderedDict();N3=n3
    def lens(c,mode):
        D=[[None]*5 for _ in range(5)]
        for i in range(5):
            for j in range(i+1,5):
                w=W(c[i],c[j]);v=[x@N3 for x in w]
                if mode=='mean': u=np.mean(v,0)
                elif mode=='shorter': u=min(v,key=lambda x:round(x@x,9))
                else: u=v
                D[i][j]=u
        if mode!='own': return np.array([[0 if i==j else (D[min(i,j)][max(i,j)]**2).sum() for j in range(5)] for i in range(5)])
        # own: choose for every pair the way that fits best with the other corners of this piece (sums close)
        best=None;am=[(i,j) for i in range(5) for j in range(i+1,5) if len(D[i][j])>1]
        for ch in itertools.product(*[range(len(D[i][j])) for i,j in am]):
            U={(i,j):D[i][j][0] for i in range(5) for j in range(i+1,5)}
            for (i,j),q in zip(am,ch): U[i,j]=D[i][j][q]
            er=sum(((U[i,j]+U[j,k]-U[i,k])**2).sum() for i in range(5) for j in range(i+1,5) for k in range(j+1,5))
            if best is None or er<best[0]-1e-9: best=(er,U)
        U=best[1];lens.er=best[0];return np.array([[0 if i==j else (U[min(i,j),max(i,j)]**2).sum() for j in range(5)] for i in range(5)])
    G=lambda l:np.linalg.eigvalsh((l[0,1:,None]+l[0,None,1:]-l[1:,1:])/2)
    amb=[any(len(W(c[i],c[j]))>1 for i in range(5) for j in range(i+1,5)) for c in core]
    rep={}
    for mode in ('mean','shorter','own'):
        bi=br=am=0;sm=9;ncl=0
        for c,p,q in zip(core,tt,amb):
            l=lens(c,mode);t2=(p[:,None]-p[None])**2/9;x=G(l+t2);y=G(l-t2);B=x[0]<1e-9;bi+=B;br+=not(y[0]<-1e-9 and y[1]>1e-9);am+=B and q;sm=min(sm,x[0])
            if mode=='own' and B: ncl+=lens.er>1e-9
        rep[mode]=(int(bi),int(br),int(am),round(float(sm),3),ncl)
    print('size',m,'pieces',len(core),'with a two-way pair',sum(amb),'| outputs not joined',len(miss),'| {tie-break: (impossible imaginary, impossible real, of the first with a two-way pair, smallest, not closing)}',rep,'%.0fs'%(time.time()-t0),flush=True)
    ins=collections.Counter(j for (i,k),j in out.items() if j is not None);inn=collections.Counter(ins[i] for i in np.nonzero(good)[0])
    # ticks by longest path
    t={};order=np.argsort(tick,kind='stable');t=tick.copy();
    par=collections.defaultdict(list)
    for (i,k),j in out.items():
        if j is not None: par[j].append(i)
    ch=0
    for i in order:
        if rad[i]<R-1 and par[i]:
            q=max(t[p] for p in par[i])+1;ch+=q!=tick[i];t[i]=q
    fa=collections.Counter()
    for i in range(5): fa.update(map(tuple,np.sort(np.delete(T,i,1),1)))
    bp=[c for c in core if (lambda l,p:G(l+(p[:,None]-p[None])**2/9)[0]<1e-9)(lens(c,'mean'),tick[c])];print('   edge kind',['across the slide (birth-like)','along the slide (screw)'][m-1],'| unit cells of edge in view about %.0f'%(np.pi*(R-2)**2/np.sqrt(np.linalg.det(E[[y for y in range(4) if y not in (f,[g,h][m-1])]]@E[[y for y in range(4) if y not in (f,[g,h][m-1])]].T))),'| bad pieces seen up to sliding along the edge',len({tuple(map(tuple,(V[np.sort(c)]-V[c].min(0)*np.array([y not in (f,[g,h][m-1]) for y in range(4)])).tolist())) for c in bp}));print('   inputs',dict(sorted(inn.items())),'| events whose longest-path tick differs',ch,'| walls not shared by two',sum(1 for q,c in fa.items() if c!=2 and all(good[list(q)])),'| same-tick pieces',int((np.diff(tt,axis=1)==0).any(1).sum()),'| not ordinary',int((tt!=np.arange(5)).any(1).sum()),flush=True)
    return dict(core=core,tt=tt,W=W,lens=lens)
if __name__=='__main__':
    for m in map(int,sys.argv[1]): test(0,1,2,m)
