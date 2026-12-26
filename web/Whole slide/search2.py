import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys,re
src=open(_R+'/web/Whole slide/slide3.py').read();exec(src[:src.index("def test(")])
m=int(sys.argv[1]);lim=float(sys.argv[2]);seed=int(sys.argv[3]);rng=np.random.default_rng(seed)
V,X,T,out,rad,R=build(0,1,2,m,R=4.6);keep=rad<3.55+m*.5;good0=rad<2.3+m*.5
n=len(V);tick=V.sum(1);good=good0;loc=np.nonzero(keep)[0]
nb=[[(out[i,k],k) for k in range(4) if out[i,k] is not None] for i in range(n)];prv=collections.defaultdict(list)
for i in range(n):
    for y,k in nb[i]: prv[y].append((i,k))
memo={};ways={}
def disp(a):
    if a in memo: return memo[a]
    res={a:{(0,0,0,0)}};fr=dict(res)
    for d in range(5):
        new=collections.defaultdict(set)
        for x,S in fr.items():
            for y,k in nb[x]:
                if y in res: continue
                for s in S: z=list(s);z[k]+=1;new[y].add(tuple(z))
        res.update(new);fr=new
    memo[a]=res;return res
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
def sp(a,b):
    if tick[a]>tick[b] or (tick[a]==tick[b] and a>b): a,b=b,a
    if (a,b) not in ways:
        r=disp(a).get(b) or two(a,b);ways[a,b]=(np.mean([np.array(s)@n3 for s in r],0)**2).sum() if r else np.nan
    return ways[a,b]
pc={};G=lambda l:np.linalg.eigvalsh((l[0,1:,None]+l[0,None,1:]-l[1:,1:])/2)
def bad(c):
    if c not in pc:
        l=np.zeros((5,5));q=l.copy()
        for i in range(5):
            for j in range(i+1,5): s=sp(c[i],c[j]);t=(tick[c[i]]-tick[c[j]])**2/9;l[i,j]=l[j,i]=s+t;q[i,j]=q[j,i]=s-t
        if np.isnan(l).any(): pc[c]=2.
        else:
            x=G(l);y=G(q);pc[c]=float((x[0]<1e-3)*(.05+max(0,-x[0]))+(y[1]<1e-3)*(.05+max(0,-y[1]))+(y[0]>-1e-3)*(.05+max(0,y[0])))
    return pc[c]
def score(X):
    T=np.sort(loc[Delaunay(X[loc]).simplices],1);T=T[good[T].any(1)];B=[c for c in map(tuple,T.tolist()) if bad(c)]
    N=n;ed=np.unique(np.concatenate([T[:,i]*N+T[:,j] for i in range(5) for j in range(i+1,5)]));ed=set(ed.tolist());ms=[(i,k) for i,k in L if not (min(i,out[i,k])*N+max(i,out[i,k]) in ed)]
    return sum(pc[c] for c in B)+1.*len(ms),B,ms,T
L=[(i,k) for (i,k),j in out.items() if good[i] and j is not None]
s,B,ms,T=score(X);print('size',m,'events',n,'start: impossible',len(B),'not joined',len(ms),'%.0fs'%(time.time()-t0),flush=True);it=0;bst=(s,X.copy(),B,ms,T)
while s>0 and time.time()-t0<lim:
    it+=1;Y=X.copy();pool=sorted({v for c in B for v in c}|{i for i,k in ms}|{out[i,k] for i,k in ms})
    pick=rng.choice(pool,size=min(len(pool),rng.integers(1,4)),replace=False);Y[pick]+=rng.normal(size=(len(pick),4))*rng.choice([.04,.1,.2,.35])
    s2,B2,ms2,T2=score(Y)
    if s2<=s+rng.exponential(.012): X,s,B,ms,T=Y,s2,B2,ms2,T2
    if s<bst[0]: bst=(s,X.copy(),B,ms,T)
s,X,B,ms,T=bst
print('size',m,'seed',seed,'tries',it,'END impossible',len(B),'not joined',len(ms),'%.0fs'%(time.time()-t0),'FOUND' if s==0 else '',flush=True)
np.savez('best_%d_%d.npz'%(m,seed),X=X,V=V,T=T)

for c in B[:12]:
    o=sorted(c,key=lambda q:tick[q]);print('  ',[tuple(int(z) for z in V[q]) for q in o],'ticks',[int(tick[q]) for q in o],'two-way pairs',sum(len(disp(a).get(b,())or ())>1 for a in o for b in o if a!=b),'score %.2f'%pc[c])
