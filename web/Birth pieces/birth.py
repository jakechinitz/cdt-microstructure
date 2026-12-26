import itertools,collections,sys,numpy as np
def build(mode,R=5,births=((0,0),)):
    """patch of Z^4, one birth at origin, family j=0. mode up/down. returns pieces (vertex tuples in path order), tick"""
    j=0; ks=(1,2,3)
    inU=lambda p: all(p[k]>=0 for k in ks) and p[j]==0      # originals that are doubled
    base=lambda p: ('o',p)
    def cop(p): # copy of p (p[j]==0)
        if inU(p): return ('y',p)
        q=list(p); q[j]+=1
        return base(tuple(q)) if mode=='up' else base(p)
    E=[tuple(int(i==a) for i in range(4)) for a in range(4)]
    add=lambda p,a: tuple(x+y for x,y in zip(p,E[a]))
    P=set()
    rng=range(-R,R+1)
    for x in itertools.product(range(-2,3),rng,rng,rng):
        for o in itertools.permutations(range(4)):
            ch=[x]
            for a in o: ch.append(add(ch[-1],a))
            if x[j]!=0: P.add(tuple(base(p) for p in ch)); continue
            low=[base(p) if p[j]==0 else cop(tuple(0 if i==j else p[i] for i in range(4))) for p in ch]
            up =[cop(p) if p[j]==0 else base(p) for p in ch]
            for c in (low,up):
                if len(set(c))==5: P.add(tuple(c))
    return P
def ticks(P):
    # longest path over the steps of the chains, start layer = sum of coordinates; copies push later events up
    nxt=collections.defaultdict(set); V=set()
    for c in P:
        V.update(c)
        for a,b in zip(c,c[1:]): nxt[a].add(b)
    order=sorted(V,key=lambda v:(sum(v[1])+(.5 if v[0]=='y' else 0)))
    t={v:sum(v[1]) for v in V}
    for v in order:
        for w in nxt[v]: t[w]=max(t[w],t[v]+1)
    # repeat until stable
    ch=True
    while ch:
        ch=False
        for v in order:
            for w in nxt[v]:
                if t[w]<t[v]+1: t[w]=t[v]+1; ch=True
    return t,nxt
def s2(T,im): r=T%4; return r*(4-r)/3+(1 if im else -1)*T*T/9
def gram(ts,im):
    n=len(ts); D=[[s2(abs(ts[a]-ts[b]),im) for b in range(n)] for a in range(n)]
    return np.array([[(D[0][a]+D[0][b]-D[a][b])/2 for b in range(1,n)] for a in range(1,n)])
def main(mode,R=5):
    P=build(mode,R); t,nxt=ticks(P)
    inner=lambda v: all(abs(c)<=R-3 for c in v[1][1:]) and -1<=v[1][0]<=1
    print('=====',mode,'pieces',len(P),'events',len(t))
    pats=collections.Counter()
    for c in P:
        ts=tuple(sorted(t[v]-min(t[w] for w in c) for v in c)); 
        if all(inner(v) for v in c): pats[ts]+=1
    for ts,n in pats.most_common(20):
        ok=True
        try: gi=np.linalg.eigvalsh(gram(ts,1)); gr=np.linalg.eigvalsh(gram(ts,0))
        except Exception as e: gi=gr=np.zeros(4)
        print('  piece ticks',ts,'count',n,'| imaginary time: smallest',round(gi[0],4),' 4-volume',round(np.sqrt(max(np.prod(gi),0))/24,5),'| real time signs',''.join('-' if x<-1e-9 else '0' if x<1e-9 else '+' for x in gr))
    W=collections.defaultdict(list)
    for c in P:
        for i in range(5): W[frozenset(c[:i]+c[i+1:])].append((c,i))
    bad=0;fold=collections.Counter();kinds=collections.Counter()
    for f,l in W.items():
        if not all(inner(v) for v in f): continue
        if len(l)!=2: bad+=1; continue
        ts=sorted(t[v] for v in f); ts=tuple(a-ts[0] for a in ts); ev=np.linalg.eigvalsh(gram(ts,0)); time_like=ev[0]<-1e-9
        # side in time: other corner later than all of the wall, earlier than all, or in between
        side=[]
        for c,i in l:
            x=t[c[i]]; m=[t[v] for v in f]; side.append('later' if x>max(m) else 'earlier' if x<min(m) else 'between')
        kinds[ts,'time-like' if time_like else 'light/space-like',tuple(sorted(side))]+=1
        if not time_like and sorted(side)!=['earlier','later']: fold[ts,tuple(sorted(side))]+=1
    print('  inner walls not shared by two:',bad,' folded walls:',sum(fold.values()),dict(fold))
    # closed around each inner event
    star=collections.defaultdict(list)
    for c in P:
        for v in c: star[v].append(c)
    odd=0;sizes=collections.Counter()
    for v,l in star.items():
        if not inner(v): continue
        F=[set() for _ in range(4)]
        for c in l:
            r=[w for w in c if w!=v]
            for k in range(1,5):
                for q in itertools.combinations(r,k): F[k-1].add(frozenset(q))
        chi=len(F[0])-len(F[1])+len(F[2])-len(F[3]); 
        # every edge link inside: vertex links of the link must be 2-spheres
        ok=chi==0
        for w in {x for q in F[0] for x in q}:
            tet=[q for q in F[3] if w in q]; e=set();n=set()
            for q in tet:
                r=[x for x in q if x!=w]; n.update(r); e.update(frozenset(z) for z in itertools.combinations(r,2))
            ok&= len(n)-len(e)+len(tet)==2
        odd+=not ok; sizes[len(l)]+=1
    print('  inner events not closing like a sphere:',odd,' pieces around an event:',dict(sorted(sizes.items())))
    # links that are single steps: edges with one tick, and all steps used by chains
    out=collections.Counter();inn=collections.Counter()
    for v in nxt:
        for w in nxt[v]:
            if t[w]-t[v]==1: out[v]+=1; inn[w]+=1
    print('  one-tick neighbours (in,out):',dict(collections.Counter((inn[v],out[v]) for v in t if inner(v))))
    return P,t
if __name__=='__main__':
    for m in ('up','down'): main(m)
