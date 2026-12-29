# where do layers touch? each piece gets its layer number (net space faces crossed, mod 10)
import sys;sys.path.insert(0,'..')
from look import *
def go(a):
    n=len(a);K=a[:,:5];sg={}
    for c in range(n):
        for (i,j),s in zip(PR,a[c,5:]):sg[K[c][i],K[c][j]]=s;sg[K[c][j],K[c][i]]=-s
    w=collections.defaultdict(list)
    for c in range(n):
        for t in combinations(sorted(K[c]),4):w[t].append(c)
    nb=[[] for _ in range(n)]
    for t,(x,y) in w.items():
        v=0
        if all(sg[e]==0 for e in combinations(t,2)):
            uy=[u for u in K[y] if u not in t][0];v=int(np.sign(sum(sg[q,uy] for q in t)))
        nb[x].append((y,v));nb[y].append((x,-v))
    h={0:0};q=[0]
    for x in q:
        for y,v in nb[x]:
            if y not in h:h[y]=h[x]+v;q.append(y)
    lay=np.array([h[c]%10 for c in range(n)]);vol=np.bincount(lay,minlength=10)
    # pieces that are neutral all round one corner, by layer = the touching layers
    un=np.zeros(10,int)
    for c in range(n):
        if any(all(sg[u,x]==0 for x in K[c] if x!=u) for u in K[c]):un[lay[c]]+=1
    return vol,un
for f in sys.argv[1:]:
    F=list(frames(f));F=F[len(F)//2:];F=F[::max(1,len(F)//12)];P=np.zeros(10);T=np.zeros(10);small=big=0
    for _,a in F:
        v,u=go(a);o=np.argsort(v);P+=v[o]/v.sum();T+=(u[o]>0)
        last=(v,u)
    print(f,'\n  layers sorted thin to fat, share of pieces %:',np.round(100*P/len(F),1),'\n  chance that layer has a touch:            ',np.round(T/len(F),2),'\n  last frame, in time order: pieces',last[0],'touch',last[1])
