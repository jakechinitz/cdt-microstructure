import sys,random,struct,json
sys.path.append('../Coupled transfer')
from validate import *
from parents import Mesh
from causal import normal_test
from functools import lru_cache
from itertools import permutations
def minus(t,x):return tuple(j for j in t if j!=x)
def label(D,x,y):return D[x,y] if x<y else -D[y,x]
def side_boundary(tets):
    q=Counter(f for t in tets for f in C(t,3))
    return {f for f,k in q.items() if k==1}
def sphere(F):
    edges=Counter(e for f in F for e in C(f,2));V=set().union(*F)
    if set(edges.values())!={2} or len(V)-len(edges)+len(F)!=2:return False
    for x in V:
        link={minus(f,x) for f in F if x in f}
        seen={next(iter(link))[0]}
        while True:
            t={u for e in link if seen.intersection(e) for u in e}
            if seen==t:break
            seen=t
        if len(t)!=len(link):return False
    # Connected surface.
    seen={next(iter(V))}
    while True:
        t={u for e in edges if seen.intersection(e) for u in e}
        if seen==t:return seen==V
        seen=t
class Link:
    def __init__(self,tets):
        self.t=sorted(tets);self.index={t:i for i,t in enumerate(self.t)}
        self.n=len(self.t);self.face=defaultdict(list)
        self.adj=[[] for _ in self.t];self.pairs=[]
        for i,t in enumerate(self.t):
            for f in C(t,3):self.face[f].append(i)
        for f,(i,j) in self.face.items():
            self.adj[i].append((j,f,next(z for z in self.t[j] if z not in f)))
            self.adj[j].append((i,f,next(z for z in self.t[i] if z not in f)))
            self.pairs.append((i,j,f))
    def draw(self,r):
        # Wilson loop-erased walks to 0, an independent uniform edge deletion.
        n=self.n;done=[False]*n;done[0]=True;path=[-1]*n
        kids=[[] for _ in range(n)]
        for i in range(1,n):
            v=i
            while not done[v]:
                w=self.adj[v][r.getrandbits(2)][0];path[v]=w;v=w
            v=i
            while not done[v]:
                done[v]=True;kids[path[v]].append(v);v=path[v]
        p=[r.randrange(1,n)]
        for v in p:p.extend(kids[v])
        return frozenset(p)
    @lru_cache(None)
    def logtau(self,p):
        ids=sorted(p);ind={v:i for i,v in enumerate(ids)}
        M=np.zeros((len(ids),len(ids)))
        for a in ids:
            for b,_,_ in self.adj[a]:
                if b in ind:M[ind[a],ind[b]]=-1;M[ind[a],ind[a]]+=1
        s,l=np.linalg.slogdet(M[1:,1:]);assert s>0
        return l
    def probability(self,p,k):
        g=frozenset(range(self.n))
        return math.exp(self.logtau(p)+self.logtau(g-p)-self.logtau(g))*k/(self.n-1)
    def template(self,q):
        return frozenset(self.index[t] for t in q)
    def transfer(self,p,i,other,j,perm):
        if 2*len(p)>other.n:return None
        m=dict(zip(self.t[i],perm));used=set(perm)
        path=[(i,j)];seen={i};out={j}
        for a,b in path:
            for z,f,w in self.adj[a]:
                if z not in p or z in seen:continue
                g=keyz(m[u] for u in f);c,d=other.face[g];k=c^d^b
                if k in out:return None
                x=next(v for v in other.t[k] if v not in g)
                if w in m:
                    if m[w]!=x:return None
                elif x in used:return None
                else:m[w]=x;used.add(x)
                path.append((z,k));seen.add(z);out.add(k)
        assert len(seen)==len(p)
        return frozenset(out)
class Study:
    def __init__(self,n):
        self.name=n;stem='../Coupled transfer/'+n+'_audit_0'
        self.K,self.E,self.L,_,self.V,_=verify(stem)
        data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
        self.B={keyz(row[:5]):int(b) for row,b in zip(data,phase(data))}
        self.Q=defaultdict(list)
        for k in sorted(self.K):
            for v in k:self.Q[v].append(k)
        self.bins={v:set(self.B[k] for k in g) for v,g in self.Q.items()}
        self.G={v:Link([minus(k,v) for k in g]) for v,g in self.Q.items()}
        self.T={e for e,t in self.E.items() if t}
        self.cases=[row for row in csv.DictReader(open('../Coupled transfer/cuts.csv')) if row['start']==n]
    def donor(self,row,r):
        x,y=map(int,[row['x'],row['y']]);a,b=[{minus(k,u) for k in self.Q[u] if v not in k} for u,v in [(x,y),(y,x)]]
        if len(a)<len(b) or (len(a)==len(b) and r.randrange(2)):x,y,a,b=y,x,b,a
        F=side_boundary(b);assert sphere(F) and len(F)==int(row['simplices'])
        D=Link(a|b);p=D.template(b)
        assert self.bins[x]==self.bins[y] and len(self.bins[x])==2
        assert abs(D.probability(p,len(F))-float(row['prob']))<1e-12
        return x,y,D,p
    @lru_cache(None)
    def screen(self,v,p,k):
        G=self.G[v];F={f for i,j,f in G.pairs if (i in p)!=(j in p)}
        if len(F)!=k:return 'amount'
        if any(self.T.isdisjoint(C((*f,v),2)) and all(keyz((v,u)) not in self.T for u in f) for f in F):return 'spatial'
        if not sphere(F):return 'sphere'
        if not normal_test((v,-1),list(F),self.T):return 'cone'
        # Fresh link edge with two spatial walls for every incident spatial triangle.
        for u in set().union(*F):
            if keyz((u,v)) not in self.T:
                g=[minus(f,u) for f in F if u in f]
                if not normal_test((v,-1,u),g,self.T):return 'cone'
                if sum(self.T.isdisjoint(C(keyz((u,v,w)),2)) for w in set().union(*g))!=2:return 'pair'
        return 'possible'
    def split(self,v,p):
        g=self.G[v];z=30001
        K=self.K-set(self.Q[v]);E=self.E.copy();L=self.L.copy()
        for i,t in enumerate(g.t):K.add(keyz((*t,z if i in p else v)))
        for i,j,f in g.pairs:
            if (i in p)!=(j in p):K.add(keyz((*f,v,z)))
        for D in [E,L]:
            D[v,z]=0
            for u in set().union(*(g.t[i] for i in p)):D[u,z]=label(D,u,v)
            used=set().union(*(g.t[i] for i in range(g.n) if i not in p))
            for u in set().union(*g.t)-used:del D[keyz((v,u))]
        return K,E,L
    @lru_cache(None)
    def full(self,v,p):
        K,E,L=self.split(v,p)
        return verify_data(K,E,L)
def verify_data(K,E,L):
    T={e for e,l in E.items() if l};tag,S=check(K,T)
    if tag!='ok':return tag
    if len({S[e]*E[e] for e in T})!=1:return 'signed'
    F={f for k in K for f in C(k,4) if T.isdisjoint(C(f,2))}
    if set(Counter(q for f in F for q in C(f,3)).values())!={2}:return 'walls'
    data=[(*k,*(E[e] for e in C(k,2))) for k in K]
    assert set(E)==set(L)=={e for k in K for e in C(k,2)}
    assert all(label(L,t[0],u)+label(L,u,v)==label(L,t[0],v) for t in K for u,v in C(t[1:],2))
    try:paired(Mesh(data));phase(data)
    except AssertionError:return 'period/pair'
    return 'ok'
def run(n,seed):
    study=Study(n);rng=random.Random(seed);out=[];examples=[]
    for case,row in enumerate(study.cases):
        x,y,D,p=study.donor(row,rng);k=int(row['simplices'])
        vertices=sorted(set(study.Q)-{y})
        eligible=set(vertices)-{x}
        # Parent corner indexing. Deleted seam simplices are not in the draw.
        corners=[v if v!=y else x for t in sorted(study.K) if not(x in t and y in t) for v in t]
        for mode in ['tree','fit']:
            h=Counter();mass=0
            for trial in range(512):
                v=rng.choice(vertices if mode=='tree' else corners)
                if v not in eligible or study.bins[v]&study.bins[x] or len(study.bins[v])!=2:
                    h['overlap']+=1;continue
                G=study.G[v]
                if mode=='tree':q=G.draw(rng)
                else:
                    i=rng.choice(sorted(p));j=rng.randrange(G.n);perm=rng.sample(G.t[j],4)
                    q=D.transfer(p,i,G,j,perm)
                    if q is None:h['fit']+=1;continue
                    inv=dict(zip(perm,D.t[i]))
                    assert G.transfer(q,j,D,i,[inv[u] for u in G.t[j]])==p
                code=study.screen(v,q,k)
                if code=='possible':code=study.full(v,q)
                h[code]+=1
                if code=='ok':
                    prob=float(row['prob'])/G.probability(q,k) if mode=='tree' else (1+(2*len(p)==D.n))/(1+(2*len(q)==G.n))
                    mass+=min(1,prob)
                    if len(examples)<12:examples.append([n,mode,x,y,v,[G.t[j] for j in sorted(q)]])
            out.append([n,case,mode,k,mass,dict(h)])
    print(n,[(m,sum(o[4] for o in out if o[2]==m),sum(Counter(o[5]) for o in out if o[2]==m) if False else sum((Counter(o[5]) for o in out if o[2]==m),Counter())) for m in ['tree','fit']],flush=True)
    with open(n+'.json','x') as f:json.dump([out,examples],f)
if __name__=='__main__':
    for i,n in enumerate(names):run(n,422130+i)
