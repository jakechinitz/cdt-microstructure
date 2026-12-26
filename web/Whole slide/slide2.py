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
def build(f,g,h,m,R=5.0,amp=1.,spring=True):
    lo=np.zeros(4,int);cen=np.zeros(4);
    for x in range(4): cen[x]=(m-1)/2 if x!=f else .5
    V=events(R+m*.5,cen);X0=V@E;b=e[g]-e[h];Om=solid(X0,f,lo,m) if m else np.zeros(len(V));X=X0+amp*Om[:,None]*(b@E)[None]
    ix={tuple(v):i for i,v in enumerate(V)}
    inD=lambda v: m>0 and v[f]==0 and all(0<=v[x]<m for x in range(4) if x!=f)
    out={}
    for i,v in enumerate(V):
        for k in range(4):
            w=v+e[k]-(b if (k==f and inD(v)) else 0);j=ix.get(tuple(w));out[i,k]=j
    rad=np.linalg.norm(X0-cen@E,axis=1)
    if spring and m:
        import scipy.sparse as sp;from scipy.sparse.linalg import spsolve
        fix=rad>R+m*.5-1.0;L=[(i,k,j) for (i,k),j in out.items() if j is not None];I=np.array([a[0] for a in L]);J=np.array([a[2] for a in L]);K=np.array([a[1] for a in L]);q=np.arange(len(L));n=len(V)
        D=sp.csr_matrix((np.r_[np.ones(len(L)),-np.ones(len(L))],(np.r_[q,q],np.r_[J,I])),shape=(len(L),n));fr=~fix;A=D[:,fr];rhs=E[K]-D[:,fix]@X[fix];X=X.copy()
        from scipy.sparse.linalg import cg
        M=(A.T@A).tocsr()
        for c in range(4): X[fr,c]=cg(M,A.T@rhs[:,c],x0=X[fr,c],rtol=1e-10)[0]
        r=np.linalg.norm(D@X-E[K],axis=1);build.strain=r.max()
    T=Delaunay(X).simplices
    return V,X,T,out,rad,R+m*.5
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
    def sp(a,b):
        if (a,b) not in L:
            r=disp(a).get(b)
            if r is None: r=two(a,b);back.add((a,b,len(r) if r else 0))
            L[a,b]=None if r is None else (np.mean([np.array(s)@n3 for s in r],0)**2).sum()
        return L[a,b]
    for c,p in zip(core,tt):
        l=np.zeros((5,5));lr=l.copy();ok=True
        for i in range(5):
            for j in range(i+1,5):
                s=sp(c[i],c[j])
                if s is None: ok=False;nop[p[j]-p[i]]+=1;continue
                q=(p[j]-p[i])**2/9;l[i,j]=l[j,i]=s+q;lr[i,j]=lr[j,i]=s-q
        if not ok: un+=1;continue
        G=lambda l:np.linalg.eigvalsh((l[0,1:,None]+l[0,None,1:]-l[1:,1:])/2)
        a=G(l);r=G(lr);small=min(small,a[0]);badim+=a[0]<1e-9;badre+=not(r[0]<-1e-9 and r[1]>1e-9)
    std=pat[(0,1,2,3,4)]
    if verbose: print('   pairs needing a backward step',len(back),'| worst link misfit %.2f'%getattr(build,'strain',0) if m else '');print('slide f%d g%d h%d size %d | events %d (tested %d) pieces %d | outputs not joined %d | inputs %s | walls not shared by two %d | ordinary pieces %d, others %s | pieces with a pair that no forward path joins %d (by tick gap %s) | impossible: imaginary %d real %d | smallest %.3f | %.0fs'%(f,g,h,m,len(V),good.sum(),len(core),len(miss),dict(sorted(inn.items())),bad,std,{''.join(str(int(x)) for x in k):v for k,v in pat.most_common(9) if k!=(0,1,2,3,4)},un,dict(nop),badim,badre,small,time.time()-t0),flush=True)
    return dict(V=V,X=X,core=core,out=out,tick=tick,miss=miss,rad=rad)
if __name__=='__main__':
    for m in map(int,sys.argv[1]): test(0,1,2,m)
