# folder that holds 'web/Whole slide/slide.py' (the repository)
_R='../..'
import numpy as np,itertools,collections,time,sys
from scipy.spatial import Delaunay
import scipy.sparse as sps
from scipy.sparse.linalg import cg
t0=time.time();n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);E=np.c_[n3,np.ones(4)/3];e=np.eye(4,dtype=int)
from slide import solid,events
def eigs(D,tk):
    t2=(tk[:,:,None]-tk[:,None,:])**2/9;g=lambda l:np.linalg.eigvalsh((l[:,0,1:,None]+l[:,0,None,1:]-l[:,1:,1:])/2);return g(D+t2),g(D-t2)
class Web:
    # patches: list of (family, set of places u in Z^4 with that extra event)
    def __init__(s,patches,R=3.4,missing_corner=False,routes=None,bounds=None):
        H=collections.Counter();U=[]
        for f,c in patches:
            for u in c: H[u,f]+=1;U.append(u)
        s.H=H;U=np.array(U if bounds is None else bounds);cen=(U.max(0)+U.min(0))/2+.125;RR=R+np.linalg.norm((U+.125-cen)@E,axis=1).max()
        V=[tuple(int(q) for q in v) for v in events(RR,cen)] if abs(cen).max()<4 else None
        A=np.array(V);D=np.zeros((len(V),4))
        for f,c in patches:
            for u in c: D+=solid(A@E,f,np.array(u),1,q=5)[:,None]*E[f][None]
        s.id=[];X=[];lab=[]
        for v,d in zip(V,D):
            h=[H[v,f] for f in range(4)]
            for r in itertools.product(*[range(q+1) for q in h]):
                if missing_corner and sum(r)>1:continue
                s.id.append((v,r));X.append(np.array(v)@E+d+sum((r[f]-0.*h[f])*E[f]*.9 for f in range(4)));lab.append(sum(v)+sum(r))
        s.ix={q:i for i,q in enumerate(s.id)};X=np.array(X);s.lab=np.array(lab);s.rad=np.linalg.norm(np.array([np.array(v)+.6*np.array(r) for v,r in s.id])@E-cen@E,axis=1);s.R=RR;s.out={}
        for i,(v,r) in enumerate(s.id):
            for f in range(4):
                if r[f]<H[v,f]: w=(v,tuple(q+(g==f) for g,q in enumerate(r)))
                else: w=(tuple(q+(g==f) for g,q in enumerate(v)),tuple(0 if g==f else q for g,q in enumerate(r)))
                if routes and (v,r,f) in routes:
                    w=routes[v,r,f]
                s.out[i,f]=s.ix.get(w)
        X=s.fit(X);s.X=X;s.nb=[[(s.out[i,f],f) for f in range(4) if s.out[i,f] is not None] for i in range(len(s.id))];s.pv=collections.defaultdict(list)
        for i in range(len(s.id)):
            for y,f in s.nb[i]: s.pv[y].append((i,f))
        t=s.lab.copy()
        for _ in range(60):
            ch=False
            for i in np.argsort(t,kind='stable'):
                for y,f in s.nb[i]:
                    if t[y]<t[i]+1: t[y]=t[i]+1;ch=True
            if not ch: break
        s.tick=t;s.c={};s.d={}
    def fit(s,X):
        L=[(i,f,j) for (i,f),j in s.out.items() if j is not None];I,K,J=np.array(L).T;q=np.arange(len(L));n=len(s.id);D=sps.csr_matrix((np.r_[np.ones(len(L)),-np.ones(len(L))],(np.r_[q,q],np.r_[J,I])),shape=(len(L),n));fix=s.rad>s.R-1.;fr=~fix;A=D[:,fr];rhs=E[K]-D[:,fix]@X[fix];X=X.copy();M=(A.T@A).tocsr()
        for c in range(4): X[fr,c]=cg(M,A.T@rhs[:,c],x0=X[fr,c],rtol=1e-10)[0]
        return X
    def ways(s,a,b,two):
        fr={a:{(0,0,0,0)}};seen={a}
        for _ in range(6):
            new=collections.defaultdict(set)
            for x,S in fr.items():
                for sg,l in ((1,s.nb[x]),(-1,s.pv[x])) if two else ((1,s.nb[x]),):
                    for y,f in l:
                        if y in seen: continue
                        for w in S: z=list(w);z[f]+=sg;new[y].add(tuple(z))
            if b in new: return new[b]
            seen.update(new);fr=new
        return None
    def fwd(s,a):
        if a not in s.d:
            res={a:{(0,0,0,0)}};fr=dict(res)
            for _ in range(5):
                new=collections.defaultdict(set)
                for x,S in fr.items():
                    for y,f in s.nb[x]:
                        if y in res: continue
                        for w in S: z=list(w);z[f]+=1;new[y].add(tuple(z))
                res.update(new);fr=new
            s.d[a]=res
        return s.d[a]
    def sp(s,a,b):
        if s.tick[a]>s.tick[b] or (s.tick[a]==s.tick[b] and a>b): a,b=b,a
        if (a,b) not in s.c:
            r=s.fwd(a).get(b) or s.ways(a,b,True);s.c[a,b]=(np.mean([np.array(q)@n3 for q in r],0)**2).sum() if r else np.nan
        return s.c[a,b]
    def isok(s,ss):
        if not len(ss): return np.zeros(0,bool),np.zeros(0,bool)
        D=np.zeros((len(ss),5,5))
        for q,p in enumerate(ss):
            for i in range(5):
                for j in range(i+1,5): D[q,i,j]=D[q,j,i]=s.sp(p[i],p[j])
        nn=np.isnan(D).any((1,2));x,y=eigs(np.nan_to_num(D),s.tick[np.array(ss)].astype(float));return (x[:,0]>1e-3)&~nn,(y[:,0]<-1e-3)&(y[:,1]>1e-3)&~nn
    def pieces(s):
        T=np.sort(Delaunay(s.X).simplices,1);return [tuple(t) for t in T[(s.rad[T]<s.R-1.1).all(1)].tolist()]
