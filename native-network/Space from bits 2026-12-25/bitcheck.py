import numpy as np, itertools, collections
# TEST 31: native flat web written as whole-number labels x1..x4 with sum 0 or 1
rng=np.random.default_rng(1);K=4
S=[x for x in itertools.product(range(-K,K+1),repeat=4) if sum(x) in(0,1)];I={x:i for i,x in enumerate(S)}
def nb(x):
    s=1 if sum(x)==0 else -1
    return [x[:i]+(x[i]+s,)+x[i+1:] for i in range(4)]
# geometry: bond vectors of the native web
d=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
P=np.array(S)@d;u=len({tuple(np.round(p,6)) for p in P});print('cells',len(S),'distinct places',u)
ang=[(d[i]@d[j]) for i in range(4) for j in range(i)];print('angle cosines between links',np.round(ang,4))
bad=0;n=0
for _ in range(60):
    o=S[rng.integers(len(S))]
    if max(map(abs,o))>1:continue
    D={o:0};q=collections.deque([o])
    while q:
        x=q.popleft()
        if D[x]==6:continue
        for y in nb(x):
            if y not in D:D[y]=D[x]+1;q.append(y)
    for y,k in D.items():n+=1;bad+=(sum(abs(a-b) for a,b in zip(y,o))!=k)
print('pairs checked',n,': steps differ from number of bits that differ in',bad)
A=np.array(S);best=collections.Counter()
for k in(3,4):
    for dirs in itertools.combinations_with_replacement(range(4),k):
        for th in itertools.product(range(-1,3),repeat=k):
            if len(set(zip(dirs,th)))<k:continue
            c=len({tuple(r) for r in (A[:,dirs]>=np.array(th)).tolist()});best[k]=max(best[k],c)
print('most answer patterns seen for 3 questions: %d of 8, for 4 questions: %d of 16'%(best[3],best[4]))
