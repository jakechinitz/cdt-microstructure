from study import *
from concurrent.futures import ProcessPoolExecutor
import time
def collapse(K,E,L,x,y):
    def im(z):return x if z==y else z
    H={keyz(map(im,t)) for t in K if x not in t or y not in t}
    A={};B={}
    for (u,v),t in E.items():
        a,b=im(u),im(v)
        if a==b:continue
        w=L[u,v]+((u==y)-(v==y))*label(L,x,y)
        if a>b:a,b=b,a;t=-t;w=-w
        assert A.setdefault((a,b),t)==t and B.setdefault((a,b),w)==w
    assert len(H)==len(K)-sum(x in t and y in t for t in K)
    return H,A,B
class Parent(Study):
    def __init__(self,s,x,y):
        self.K,self.E,self.L=collapse(s.K,s.E,s.L,x,y)
        self.T={e for e,t in self.E.items() if t}
        self.B={keyz(x if v==y else v for v in t):s.B[t] for t in s.K if x not in t or y not in t}
        self.vertices=sorted(set(s.G)-{y})
        adj={v for e in s.E if y in e for v in e}
        self.G={v:G for v,G in s.G.items() if v not in adj}
        self.local={v:[] for v in adj if v!=y}
        self.Q=defaultdict(list)
        for t in self.K:
            for v in t:
                self.Q[v].append(t)
                if v in self.local:self.local[v].append(minus(t,v))
        self.rounds={v:{self.B[keyz((*t,v))] for t in links} for v,links in self.local.items()}
        self.bins={v:self.rounds.get(v,s.bins[v]) for v in self.vertices}
    def graph(self,v):
        if v not in self.G:self.G[v]=Link(self.local[v])
        return self.G[v]
    def restore(self,v,y,q,gauge):
        K,E,L=self.split(v,q);z=30001
        # Convert the temporary split vertex to y and restore the chosen lift.
        H={keyz((*t[:-1],y)) if t[-1]==z else t for t in K}
        for a,b in list(E):
            if b!=z:continue
            key=keyz((a,y));sgn=1 if a<y else -1
            E[key]=sgn*E.pop((a,z));L[key]=sgn*(L.pop((a,z))+gauge)
        return H,E,L
    def screen2(self,v,p,k):
        G=self.graph(v)
        if len(self.bins[v])!=2:return False
        if sum((i in p)!=(j in p) for i,j,f in G.pairs)!=k:return False
        return self.screen(v,p,k)=='possible'
def runpilot(i):
    n=names[i];s=Study(n);seed=237901+i;r=random.Random(seed);data=[];checked={};start=time.time()
    for case,row in enumerate(s.cases):
        x,y,D,p=s.donor(row,r);k=int(row['simplices']);P=Parent(s,x,y)
        assert P.graph(x).t==D.t and P.screen2(x,p,k)
        assert P.restore(x,y,p,label(s.L,x,y))==(s.K,s.E,s.L)
        for rep in range(16):
            h=dict(start=n,case=case,rep=rep,x=x,y=y,v=-1,k=k,tries=64,step='empty',acc=0.,delta=0.,old=float(row['prob']),new=0.,cut='')
            data.append(h)
            for step in range(1,65):
                v=r.choice(P.vertices);G=P.graph(v);q=G.draw(r)
                if P.screen2(v,q,k):break
            else:continue
            h.update(tries=step,v=v,cut='.'.join(map(str,sorted(q))))
            if P.bins[x]&P.bins[v]:h['step']='overlap';continue
            prob=G.probability(q,k);a=min(1.,float(row['prob'])/prob);h.update(new=prob,acc=a)
            assert math.isclose(prob*a,h['old']*min(1.,prob/h['old']),rel_tol=1e-12)
            if r.random()>=a:h['step']='ratio';continue
            H,A,B=P.restore(v,y,q,0)
            assert len(H)==len(s.K) and set().union(*H)==set(s.Q)
            assert collapse(H,A,B,v,y)==(P.K,P.E,P.L)
            key=(case,v,q)
            if key not in checked:checked[key]=verify_data(H,A,B)
            h['step']=checked[key]
            if h['step']!='ok':continue
            records=[(*t,*(A[e] for e in C(t,2))) for t in sorted(H)]
            ph=phase(records)
            vb={tuple(t[:5]):int(j) for t,j in zip(records,ph)}
            shifts={(vb[t]-P.B[t])%10 for t in H&P.K}
            assert len(shifts)==1
            shift=shifts.pop()
            parts=[set() for _ in range(10)]
            for t,b in vb.items():parts[(b-shift)%10].update(t)
            expect=[{u for u,bins in s.bins.items() if j in bins and u!=y}|({y} if j in P.bins[v] else set()) for j in range(10)]
            assert parts==expect
            V=np.roll(np.bincount(ph,minlength=10),-shift)
            assert all((V[j]<s.V[j] if j in P.bins[x] else V[j]>s.V[j] if j in P.bins[v] else V[j]==s.V[j]) for j in range(10))
            h['delta']=float(amp(V)-amp(s.V))
    with open(n+'_pilot.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
    print(n,Counter(h['step'] for h in data),sum(h['tries'] for h in data),sum(h['delta']**2 for h in data),round(time.time()-start,2),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:runpilot(int(sys.argv[1]))
    else:
        from concurrent.futures import ThreadPoolExecutor
        def launch(i):subprocess.run([sys.executable,'-B','pilot.py',str(i)],check=True)
        with ThreadPoolExecutor(2) as pool:list(pool.map(launch,range(4)))
