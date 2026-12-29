import sys,numpy as np,collections
from itertools import combinations
P=2147483629
PR=list(combinations(range(5),2))
def frames(f):
    b=open(f,'rb').read();o=0
    while o<len(b):
        i,n=np.frombuffer(b,'<i4',2,o);o+=8
        a=np.frombuffer(b,'<i2',15*n,o).reshape(n,15).astype(int);o+=30*n
        yield int(i),a
def layers(a):
    """winding on edges: integrate crossings of space faces on the dual graph (own code), loop length by BFS"""
    n=len(a);K=a[:,:5];S=[{} for _ in range(n)]
    sg={}
    for c in range(n):
        for (i,j),s in zip(PR,a[c,5:]):sg[K[c][i],K[c][j]]=s;sg[K[c][j],K[c][i]]=-s
    w=collections.defaultdict(list)
    for c in range(n):
        for t in combinations(sorted(K[c]),4):w[t].append(c)
    nb=[[] for _ in range(n)]
    for t,(x,y) in w.items():
        v=0
        if all(sg[e]==0 for e in combinations(t,2)):
            ux=[u for u in K[x] if u not in t][0];uy=[u for u in K[y] if u not in t][0];sx=int(np.sign(sum(sg[q,ux] for q in t)));sy=int(np.sign(sum(sg[q,uy] for q in t)))
            assert sx==-sy and sx;v=sy   # crossing x->y goes in time direction sy
        nb[x].append((y,v,t));nb[y].append((x,-v,t))
    h=[None]*n;h[0]=0;q=[0];tree=set()
    for x in q:
        for y,v,t in nb[x]:
            if h[y] is None:h[y]=h[x]+v;q.append(y);tree.add(t)
    res=[h[x]+v-h[y] for x in range(n) for y,v,t in nb[x]]
    D=int(np.gcd.reduce(np.abs(res)))
    # path in star of v: potential of each piece around v relative to a reference piece
    st=collections.defaultdict(list)
    for c in range(n):
        for v in K[c]:st[v].append(c)
    pot={}
    for v in st:
        r=st[v][0];pot[v,r]=0;q=[r]
        for x in q:
            for y,s,t in nb[x]:
                if v in t:
                    m=(h[x]+s-h[y])//D
                    if (v,y) not in pot:pot[v,y]=pot[v,x]+m;q.append(y)
                    else:assert pot[v,y]==pot[v,x]+m
    W={}
    for c in range(n):
        for i,j in combinations(K[c],2):
            z=pot[i,c]-pot[j,c]
            assert W.get((i,j),z)==z;W[i,j]=z;W[j,i]=-z
    adj=collections.defaultdict(list)
    for (i,j),z in W.items():adj[i].append((j,z))
    L=99
    for s in adj:
        d={(s,0):0};q=[(s,0)]
        for x in q:
            if d[x]*1>=L-1:break
            for y,z in adj[x[0]]:
                k=(y,x[1]+z)
                if abs(k[1])>2 or k in d:continue
                d[k]=d[x]+1;q.append(k)
                if y==s and abs(k[1])==1:L=min(L,d[k])
    tp=set()
    for c in range(n):
        for i in range(5):
            if all(sg[K[c][i],u]==0 for u in K[c] if u!=K[c][i]):tp.add(K[c][i])
    ty=collections.Counter()
    un=0
    for c in range(n):
        z=[tuple(sorted(sg[u,x] for x in K[c] if x!=u)) for u in K[c]]
        # sliced iff 'spacelike or same' is an equivalence with two classes
        ok=all(not(sg[p,q]==0 and sg[q,r]==0 and sg[p,r]) for p in K[c] for q in K[c] for r in K[c] if len({p,q,r})==3)
        un+=not ok
    return D,L,len(tp),len(st),un/n
if __name__=='__main__':
    for f in sys.argv[1:]:
        F=list(frames(f));F=F[len(F)//2:];F=F[::max(1,len(F)//12)]
        R=np.array([layers(a) for _,a in F])
        print(f,'layers',set(R[:,0]),'loop',dict(collections.Counter(R[:,1].astype(int))),'| touching points mean %.1f max %d of %.0f'%(R[:,2].mean(),R[:,2].max(),R[:,3].mean()),'| unsliced pieces %.0f%% (first half %.0f%% second %.0f%%)'%(100*R[:,4].mean(),100*R[:len(R)//2,4].mean(),100*R[len(R)//2:,4].mean()),flush=True)
