from block import *
def phase(b,L):return (2*L+3-2*b.origin)%b.m
def shifts(b,L):
    return [a+((phase(b,L)-sum(a))%b.m,) for a in product(range(b.m),repeat=3)]
def dual(x,d,m):return tuple((a-y)%m for a,y in zip(d,x))
def count(b,L):
    g=defaultdict(list);m=b.m
    for d in shifts(b,L):g[tuple(sorted(d))].append(d)
    assert len(g)==len(set(tuple(sorted(d)) for d in shifts(b,L)))
    rows=[]
    for d,orbit in sorted(g.items()):
        sym=prod(math.factorial(v) for v in Counter(d).values())
        assert len(orbit)*sym==24
        ok=0
        for i in I:
            reduced=d[:i]+d[i+1:]
            ok+=sum(dual(x,reduced,m) in b.active[i] for x in b.active[i])
        rows.append(dict(L=L,delta=d,orbit=len(orbit),C=sym,passed=ok,lost=4*b.n**3-ok))
    assert sum(Q(1,x['C']) for x in rows)==Q(m**3,24)
    return rows
def certify_pole(b,L):
    # Upper bound on the order of the automorphism group of an unframed half.
    t=b.t
    early=[x for x in b.at[b.birth+1] if sum((x,i) in b.pred for i in I)==1]
    assert len(early)==4
    roots={b.pred[x,i] for x in early for i in I if (x,i) in b.pred}
    assert roots=={b.pole}
    out=defaultdict(set)
    for (x,i),y in b.out.items():out[x].add(y)
    cube={():b.pole}
    for i in I:cube[i,]=b.out[b.pole,i]
    for k in (2,3,4):
        for a in combinations(I,k):
            shared=set.intersection(*(out[cube[y]] for y in combinations(a,k-1)))
            assert len(shared)==1
            cube[a]=next(iter(shared))
    flag=tuple(cube[tuple(range(k))] for k in range(5))
    assert flag in {f for f,p in b.w.P if f[0]==b.pole}
    # Check face connectivity, so fixing the flag determines all vertices.
    owner={};parent=[]
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for f,_ in b.w.P:
        if t[f[0]]>=L:continue
        i=len(parent);parent.append(i)
        for k in range(5):
            face=f[:k]+f[k+1:]
            if face in owner:parent[root(i)]=root(owner.pop(face))
            else:owner[face]=i
    assert len(set(map(root,range(len(parent)))))==1
    return flag
class Sewn:
    def __init__(self,b,L,d,R=None):
        if R is None:R=L
        F=self.F=L+R+3
        assert sum(d)%b.m==(F-2*b.origin)%b.m
        self.t={v:b.t[v] for v in b.t if b.t[v]<L+4}
        N=len(b.t)
        seam={(b.t[v],b.chart[v]):v for v in self.t if L<=b.t[v]}
        assert len(seam)==4*b.m**3
        right={v:(v+N if b.t[v]<R else seam[F-b.t[v],dual(b.chart[v],d,b.m)]) for v in b.t if b.t[v]<R+4}
        assert len(right)==len(set(right.values()))
        for v,u in right.items():
            if u in self.t:assert self.t[u]==F-b.t[v]
            self.t[u]=F-b.t[v]
        a=[(f,p) for f,p in b.w.P if b.t[f[0]]<L]
        assert all(f[-1] in self.t for f,p in a)
        self.P=a+[(tuple(right[v] for v in reversed(f)),p[::-1]) for f,p in b.w.P if b.t[f[0]]<R]
        self.arrows={};self.pred={}
        for (v,i),u in b.out.items():
            sides=[]
            if u in self.t:sides.append((v,u))
            if u in right:sides.append((right[u],right[v]))
            for x,y in sides:
                assert self.arrows.setdefault((x,i),y)==y
                assert self.pred.setdefault((y,i),x)==x
        self.at=defaultdict(list)
        for v,j in self.t.items():self.at[j].append(v)
    def audit(self):
        faces=defaultdict(list);null=folds=0
        for f,p in self.P:
            h=tuple(self.t[x]-self.t[f[0]] for x in f)
            assert all(y>x for x,y in zip(h,h[1:]))
            shape(h)
            for j in range(5):faces[f[:j]+f[j+1:]].append(f[j])
        for f,u in faces.items():
            a=self.t[f[0]];z=self.t[f[-1]]
            if len(u)==1:
                assert a==0 or z==self.F
                continue
            assert len(u)==2 and u[0]!=u[1]
            if z-a==3:
                null+=1
                r,s=sorted(self.t[v] for v in u)
                folds+=int(not r<a<z<s)
        assert folds==0
        return dict(null=null,folds=folds,pieces=len(self.P))
    def wire_plan(self):
        # A slot can stay occupied across a multi-tick arrow. No extra copies.
        self.inp=[];self.exit=[];self.batches=[]
        for t in range(self.F+1):
            a=self.at[t];idx={v:k for k,v in enumerate(a)}
            for v in a:
                for i in I:
                    if (v,i) not in self.pred:self.inp.append((v,i))
                    if (v,i) not in self.arrows:self.exit.append((v,i))
        ports={k:i for i,k in enumerate(self.inp)}
        for t in range(self.F+1):
            keys=[(v,i) for v in self.at[t] for i in I]
            ind=np.array([ports[k] for k in keys])
            assert len(set(ind))==len(keys)
            for k,index in zip(keys,ind):
                if k in self.arrows:ports[self.arrows[k],k[1]]=index
            self.batches.append(ind)
        self.last=np.array([ports[k] for k in self.exit])
        assert sorted(self.last.tolist())==list(range(len(self.inp)))
        self.active=4*len(self.at[0]);self.total=len(self.inp)
        self.visible=np.array([self.t[v]==self.F for v,i in self.exit])
        assert self.visible.sum()==self.active
        return int(sum(self.last[self.visible]<self.active))
    def push(self,x,coin,back=False):
        z=x.copy()
        if back:z[self.last]=x
        U=coin.conj().T if back else coin
        for idx in (self.batches[::-1] if back else self.batches):
            z[idx]=(U@z[idx].reshape(-1,4,z.shape[1])).reshape(len(idx),-1)
        return z if back else z[self.last]
    def recovery(self):
        rng=np.random.default_rng(431)
        x=rng.normal(size=(self.total,3))+1j*rng.normal(size=(self.total,3))
        H=np.kron([[1,1],[1,-1]],[[1,1],[1,-1]])/2
        y=self.push(x,H)
        err=np.linalg.norm(self.push(y,H,True)-x)/np.linalg.norm(x)
        assert err<1e-11
        s=self.push(np.eye(self.total,self.active),H)[self.visible]
        return dict(adjoint_error=float(err),mixed_visible=float((s*s).sum()/self.active),active=self.active,total=self.total)
if __name__=='__main__':
    b=Block(4,[(0,0,0,8)],38)
    print(certify_pole(b,b.end))
    for L in [22,23,24]:
        a=count(b,L)
        print(L,phase(b,L),len(a),Counter((x['lost']) for x in a))
    for r in sorted(count(b,23),key=lambda r:r['lost'])[:1]:
        s=Sewn(b,23,r['delta']);print(s.audit(),s.wire_plan(),r,s.recovery())
