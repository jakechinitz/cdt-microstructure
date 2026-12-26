# folder that holds 'web/Whole slide/slide.py' (the repository)
_R='../..'
import numpy as np,itertools,collections,time,sys
from scipy.spatial import Delaunay
import scipy.sparse as sps
from scipy.sparse.linalg import cg
t0=time.time();n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);E=np.c_[n3,np.ones(4)/3];e=np.eye(4,dtype=int)
sys.path.insert(0,_R+'/web/Whole slide');src=open(_R+'/web/Whole slide/slide.py').read();ns={};exec(src[:src.index('def build(')],ns);solid=ns['solid'];events=ns['events']
def eigs(D,tk):
    t2=(tk[:,:,None]-tk[:,None,:])**2/9;g=lambda l:np.linalg.eigvalsh((l[:,0,1:,None]+l[:,0,None,1:]-l[:,1:,1:])/2);return g(D+t2),g(D-t2)
class Web:
    def __init__(s,kind,end,m,R=3.9,j=0,k=1,cells=None):
        s.kind,s.m=kind,m;lo=np.zeros(4,int);C=None if cells is None else np.array(cells);cen=np.array([.5 if x==j else (m-1)/2 for x in range(4)]) if C is None else np.r_[.5,(C.max(0)+C.min(0))/2];RR=R+m*.5 if C is None else R+np.linalg.norm((np.c_[np.full(len(C),.5),C]-cen)@E,axis=1).max();V=[tuple(int(q) for q in v) for v in events(RR,cen)]
        b=e[j]-e[k] if kind=='sideways' else -e[k] if kind=='slide' else e[j];cs=None if cells is None else set(cells);inD=(lambda v:v[j]==0 and all(0<=v[x]<m for x in range(4) if x!=j)) if cells is None else (lambda v:v[0]==0 and tuple(v[1:]) in cs)
        s.id=V+[('y',)+v for v in V if inD(v) and kind!='slide'];s.ix={v:i for i,v in enumerate(s.id)};nl=len(V);A=np.array(V);Om=solid(A@E,j,lo,m) if cells is None else sum(solid(A@E,0,np.r_[0,c],1,q=6) for c in C)
        X=np.zeros((len(s.id),4));X[:nl]=A@E+Om[:,None]*(b@E)
        for i in range(nl,len(s.id)): u=np.array(s.id[i][1:]);X[i]=u@E+E[j]-.5*(b@E)+0*Om[0]
        s.out={};add=lambda v,w:tuple(int(a+c) for a,c in zip(v,w));s.left=[]
        for i,v in enumerate(s.id):
            for f in range(4):
                if v[0]=='y':
                    u=v[1:]
                    if f==j: w=add(add(u,e[j]),e[k]) if kind=='sideways' else add(u,e[j])
                    else:
                        w=add(u,e[f]);w=('y',)+w if inD(w) else None
                        if w is None: s.left.append((i,f))
                elif kind=='slide' and f==j and inD(v): w=add(add(v,e[j]),e[k]);w=w if inD(add(v,e[k])) or end!='mirror' else None
                else: w=('y',)+v if (f==j and inD(v)) else add(v,e[f])
                s.out[i,f]=s.ix.get(w) if w is not None else None
        s.lab=np.array([sum(v[1:])+1 if v[0]=='y' else sum(v) for v in s.id]);s.rad=np.r_[np.linalg.norm(A@E-cen@E,axis=1),np.linalg.norm(X[nl:]-cen@E,axis=1)] if len(s.id)>nl else np.linalg.norm(A@E-cen@E,axis=1);s.R=RR
        X=s.fit(X)
        if end=='four':
            for i,f in s.left:
                used={s.out[i,g] for g in range(4)};c=[q for q in range(len(s.id)) if s.lab[q]>s.lab[i] and q not in used and q!=i];q=min(c,key=lambda q:np.linalg.norm(X[q]-X[i]-E[f]));s.out[i,f]=q
            X=s.fit(X)
        s.X=X;s.nb=[[(s.out[i,f],f) for f in range(4) if s.out[i,f] is not None] for i in range(len(s.id))];s.pv=collections.defaultdict(list)
        for i in range(len(s.id)):
            for y,f in s.nb[i]: s.pv[y].append((i,f))
        # ticks: longest path, start = label
        t=s.lab.copy();
        for _ in range(60):
            ch=False
            for i in np.argsort(t,kind='stable'):
                for y,f in s.nb[i]:
                    if t[y]<t[i]+1: t[y]=t[i]+1;ch=True
            if not ch: break
        s.tick=t;s.late=[i for i in range(len(s.id)) if t[i]!=s.lab[i]];s.c={};s.d={}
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
if __name__=='__main__':
    for kind in ('plain','sideways'):
        for end in ('four','mirror'):
            for m in (1,2):
                w=Web(kind,end,m);P=w.pieces();a,b=w.isok(P);g=w.rad<w.R-2.;ins=collections.Counter(len(w.pv[i]) for i in np.nonzero(g)[0]);outs=collections.Counter(len(w.nb[i]) for i in np.nonzero(g)[0])
                ed={q for p in P for q in itertools.combinations(p,2)};mis=sum((min(i,j),max(i,j)) not in ed for (i,f),j in w.out.items() if j is not None and g[i])
                edge=max([w.rad[i] for i in w.late] or [0])
                print('%s, end %s, size %d | new events %d | events late: %d (out to radius %.1f of %.1f) | inputs %s outputs %s | pieces %d impossible: imaginary %d real %d | outputs not joined %d  %.0fs'%(kind,end,m,m**3,len(w.late),edge,w.R,dict(sorted(ins.items())),dict(sorted(outs.items())),len(P),(~a).sum(),(~b).sum(),mis,time.time()-t0),flush=True)
