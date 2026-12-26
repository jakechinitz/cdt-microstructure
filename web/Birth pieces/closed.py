import itertools,collections,sys,numpy as np
from birth import gram
class Web:
    def __init__(s,n,T):
        s.n=n;s.T=T;s.ids={};s.P=[];s.lost=[]   # piece: (v0..v4),(f1..f4)
        def vid(p):
            q=((p[0])%n,(p[1])%n,(p[2])%n,sum(p)); return s.ids.setdefault(q,len(s.ids))
        s.home={}
        for a in itertools.product(range(n),repeat=3):
            for t in range(T):
                x=(a[0],a[1],a[2],t-sum(a))
                for o in itertools.permutations(range(4)):
                    ch=[x]
                    for f in o: y=list(ch[-1]);y[f]+=1;ch.append(tuple(y))
                    s.P.append((tuple(vid(p) for p in ch),o))
        s.N=len(s.ids); s.t0={v:k[3] for k,v in s.ids.items()}
    def nextmap(s,P=None):
        m={}
        for v,f in (P or s.P):
            for i in range(4): m.setdefault((v[i],f[i]),set()).add(v[i+1])
        return m
    def birth(s,u0,j,mode='up'):
        # forward only, everything read from neighbouring pieces
        byb=collections.defaultdict(list);wall=collections.defaultdict(list)
        for q,(v,f) in enumerate(s.P):
            for x in v[:f.index(j)+1]: byb[x].append(q)
            for i in range(5): wall[v[:i]+v[i+1:]].append(q)
        def across(q,x):  # piece on the other side of the wall opposite corner x
            v=s.P[q][0];l=wall[tuple(y for y in v if y!=x)]
            r=[k for k in l if k!=q]; return r[0] if r else None
        U={u0};todo=[u0];slab=set()
        while todo:
            u=todo.pop()
            for q in byb[u]:
                slab.add(q);v,f=s.P[q];i=f.index(j)
                for x in v[v.index(u)+1:i+1]:
                    if x not in U: U.add(x);todo.append(x)
        for q in list(slab):            # pieces that touch the copied sheet only from above
            c=q;i=s.P[q][1].index(j)
            for k in range(i,0,-1):
                vv=s.P[c][0];n=across(c,vv[k])
                if n is None: break
                w,g=s.P[n]
                if g.index(j)!=k-1: break
                slab.add(n);c=n
        y={}
        def Y(p):
            if p not in y: y[p]=s.N;s.N+=1
            return y[p]
        new=[];keep=0;fail=0;gone=set()
        for q in slab:
            v,f=s.P[q];i=f.index(j)
            low=list(v[:i+1]);upp=list(v[i+1:]);tops=[None]*(i+1);tops[i]=v[i+1];ok=True
            c=q
            for k in range(i,0,-1):            # move the j-step down one place at a time
                vv=s.P[c][0];n=across(c,vv[k])
                if n is None: ok=False;break
                w,g=s.P[n]
                if g.index(j)!=k-1 or w[k+1:]!=vv[k+1:]: ok=False;break
                tops[k-1]=w[k];c=n
            bots=[None]*len(upp);c=q
            if ok:
                bots[0]=v[i]
                for k in range(i+1,4):          # move the j-step up
                    vv=s.P[c][0];n=across(c,vv[k])
                    if n is None: ok=False;break
                    w,g=s.P[n]
                    if g.index(j)!=k or w[:k]!=vv[:k]: ok=False;break
                    bots[k-i]=w[k];c=n
            if not ok: fail+=1;s.lost.append(q);new.append((v,f));continue
            lo=tuple(low)+tuple((Y(p) if p in U else z) for p,z in zip(bots,upp))
            up=tuple((Y(p) if p in U else z) for p,z in zip(low,tops))+tuple(upp)
            for c2 in (lo,up):
                if len(set(c2))==5: new.append((c2,f))
        s.P=[p for q,p in enumerate(s.P) if q not in slab]+new
        return dict(slab=len(slab),U=len(U),fail=fail)
    def ticks(s):
        out=collections.defaultdict(set);ind=collections.Counter()
        E=set()
        for v,f in s.P:
            for a,b in zip(v,v[1:]): E.add((a,b))
        for a,b in E: out[a].add(b);ind[b]+=1
        V={x for e in E for x in e}; t={v:0 for v in V}; 
        # start layer: the original first layer keeps tick 0
        todo=[v for v in V if ind[v]==0];seen=0
        while todo:
            u=todo.pop();seen+=1
            for w in out[u]:
                t[w]=max(t[w],t[u]+1);ind[w]-=1
                if ind[w]==0: todo.append(w)
        if seen!=len(V): raise SystemExit('time loop')
        return t
def report(w,lo,hi,show=True):
    t=w.ticks();P=w.P;inner=lambda v: lo<=t[v]<=hi
    W=collections.defaultdict(list)
    for c,f in P:
        for i in range(5): W[tuple(sorted(c[:i]+c[i+1:]))].append(c[i])
    bad=0;fold=collections.Counter();when=collections.Counter()
    for f,l in W.items():
        if not all(inner(v) for v in f): continue
        if len(l)!=2: bad+=1;continue
        ts=sorted(t[v] for v in f);t0=ts[0];rel=tuple(a-t0 for a in ts)
        ev=np.linalg.eigvalsh(gram(rel,0)) if len(set(rel))==4 else None
        if ev is not None and ev[0]<-1e-9: continue
        side=tuple(sorted('later' if t[x]>ts[-1] else 'earlier' if t[x]<ts[0] else 'between' for x in l))
        if side!=('earlier','later'): fold[rel,side]+=1;when[t0]+=1
    pats=collections.Counter();pt=collections.defaultdict(collections.Counter)
    for c,f in P:
        a=min(t[v] for v in c);r=tuple(sorted(t[v]-a for v in c));
        if inner(c[0]) and inner(c[4]): pats[r]+=1;pt[r][a]+=1
    star=collections.defaultdict(list)
    for c,f in P:
        for v in c: star[v].append(c)
    odd=0;cnt=collections.Counter()
    for v,l in star.items():
        if not inner(v): continue
        cnt[len(l)]+=1
        n0={x for c in l for x in c}-{v};e=set();tr=set()
        for c in l:
            r=sorted(x for x in c if x!=v); e.update(itertools.combinations(r,2)); tr.update(itertools.combinations(r,3))
        ok=len(n0)-len(e)+len(tr)-len(l)==0
        for x in n0:
            tet=[c for c in l if x in c];nn=set();ee=set()
            for c in tet:
                r=sorted(z for z in c if z!=x and z!=v);nn.update(r);ee.update(itertools.combinations(r,2))
            ok&=len(nn)-len(ee)+len(tet)==2
        odd+=not ok
    print('  walls not shared by two',bad,'| events not closing like a sphere',odd,'| folded walls',sum(fold.values()),dict(fold.most_common(6)),'at ticks',dict(sorted(when.items())))
    for r,n in pats.most_common(12):
        if len(set(r))==5: g=np.linalg.eigvalsh(gram(r,1));vol=np.sqrt(max(np.prod(g),0))/24;gr=np.linalg.eigvalsh(gram(r,0));sg=''.join('-' if x<-1e-9 else '0' if x<1e-9 else '+' for x in gr);txt='4-volume %.4f smallest %.3f real %s'%(vol,g[0],sg)
        else: txt='same-tick'
        print('   ',r,n,txt,'' if r==(0,1,2,3,4) else 'first ticks %d to %d'%(min(pt[r]),max(pt[r])))
    ev=collections.Counter(t.values());pc=collections.Counter(min(t[v] for v in c) for c,f in P)
    print('  events per tick',[ev[k] for k in range(lo,hi+1)]);print('  pieces per tick',[pc[k] for k in range(lo,hi+1)])
    I=collections.defaultdict(set);O=collections.defaultdict(set)
    for c,f in P:
        for a,b in zip(c,c[1:]): O[a].add(b);I[b].add(a)
    print('  links (in,out)',dict(collections.Counter((len(I[v]),len(O[v])) for v in t if inner(v))),' pieces around an event',dict(sorted(cnt.items())))
    return t
if __name__=='__main__':
    n=int(sys.argv[1]);T=int(sys.argv[2]);mode=sys.argv[3]
    w=Web(n,T);print('closed box',n,'wide,',mode);print(' before');report(w,6,T-6)
    u0=w.ids[(0,0,0,8)]
    for j in range(4):
        r=w.birth(u0,j,mode);print(' after sheet of family',j,r)
        if j==0 or j==3: report(w,6,T-6)
