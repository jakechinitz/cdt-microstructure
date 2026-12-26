import itertools,collections
A=[('A',i) for i in range(8)];B=[('B',i) for i in range(8)]
col=lambda v:(0 if v[0]=='A' else 1)+2*(v[1]%2)
T=[tuple(sorted((('A',i),('A',(i+1)%8),('B',j),('B',(j+1)%8)),key=col)) for i in range(8) for j in range(8)]
def check(T,col):
    V={v for t in T for v in t};E={frozenset(e) for t in T for e in itertools.combinations(t,2)};F=collections.Counter(frozenset(f) for t in T for f in itertools.combinations(t,3))
    nb=collections.defaultdict(set)
    for e in E: a,b=e;nb[a].add(b);nb[b].add(a)
    nx={tuple(sum(col(u)==(col(v)+k)%4 for u in nb[v]) for k in (1,2,3)) for v in V}
    ok=True
    for v in V:
        L=[tuple(x for x in t if x!=v) for t in T if v in t];e={frozenset(q) for t in L for q in itertools.combinations(t,2)};n={x for t in L for x in t};ok&=len(n)-len(e)+len(L)==2
    return dict(corners=len(V),cells=len(T),coloured=all(sorted(map(col,t))==[0,1,2,3] for t in T),faces_paired=set(F.values())=={2},next_opposite_previous=nx,links_are_spheres=ok,euler=len(V)-len(E)+len(F)-len(T))
print(check(T,col))
# the 4D web
P=[]
for t in T:
    for s in range(4,24): P.append(tuple((t[(s+k)%4],s+k) for k in range(5)))
O=collections.defaultdict(set);I=collections.defaultdict(set);W=collections.Counter()
for p in P:
    for a,b in itertools.combinations(p,2):
        if b[1]-a[1]==1: O[a].add(b);I[b].add(a)
    for f in itertools.combinations(p,4): W[f]+=1
mid=[v for p in P for v in p if 9<=v[1]<=18]
print('web: links out',{len(O[v]) for v in mid},'in',{len(I[v]) for v in mid},'inner walls',set(n for f,n in W.items() if min(x[1] for x in f)>=9 and max(x[1] for x in f)<=18),'events per tick',len({v for v in mid if v[1]==12}),'pieces per event',sum(1 for p in P if p[0][1]==12)/len({v for v in mid if v[1]==12}))
