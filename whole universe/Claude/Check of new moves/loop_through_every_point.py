import sys,collections,os
from itertools import combinations
def load(stem):
    K=[];D={}
    for l in open(stem+'.txt'):
        a=list(map(int,l.split()));K.append(a[:5])
    W={}
    vals=[int(x) for x in open(stem+'.wind').read().replace(',',' ').split()]
    assert len(vals)==4*len(K)
    for c,p in enumerate(K):
        x=[0]+vals[4*c:4*c+4]
        for i,j in combinations(range(5),2):
            w=x[j]-x[i];assert W.get((p[i],p[j]),w)==w;W[p[i],p[j]]=w;W[p[j],p[i]]=-w
    return K,W
def run(stem):
    K,W=load(stem);adj=collections.defaultdict(set)
    for s in K:
        for i,j in combinations(s,2):adj[i].add(j);adj[j].add(i)
    miss=sum((i,j) not in W for i in adj for j in adj[i])
    bad=sum(W.get((a,b),0)+W.get((b,c),0)!=W.get((a,c),0) for s in K for a,b,c in combinations(s,3))
    L={}
    for v in adj:
        dist={(v,0):0};q=collections.deque([(v,0)]);r=None
        while q and r is None:
            u,k=q.popleft()
            for t in adj[u]:
                n=(t,k+W.get((u,t),0))
                if abs(n[1])>3 or n in dist:continue
                dist[n]=dist[u,k]+1
                if t==v and abs(n[1])==1:r=dist[n];break
                q.append(n)
        L[v]=r
    c=collections.Counter(L.values());w=collections.Counter()
    for s in K:w[min(L[v] for v in s)]+=1
    x=sorted(L.values());g=x[0]
    print(os.path.basename(stem),'pieces',len(K),'points',len(L),'| missing',miss,'bad triangles',bad,'| shortest loop through a point: min %d median %d max %d | points on a loop of length %d: %d | pieces touching one: %.0f%%'%(x[0],x[len(x)//2],x[-1],g,c[g],100*w[g]/len(K)))
for s in sys.argv[1:]:run(s)
