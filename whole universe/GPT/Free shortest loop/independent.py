from clock_section import *
from collections import defaultdict,Counter,deque
from causal import check
def verify(stem):
 r=np.loadtxt(stem+'.txt',dtype=int);f=np.c_[np.zeros(len(r),int),np.loadtxt(stem+'.wind',dtype=int)]
 K=set();L={};edges={};walls=Counter()
 for row,j in zip(r,f):
  p=row[:5];s=tuple(sorted(p));assert s not in K;K.add(s);walls.update(C(s,4))
  for x,(a,b) in enumerate(C(range(5),2)):
   i,k=p[a],p[b];v=row[5+x];w=j[b]-j[a]
   if i>k:i,k=k,i;w=-w;v=-v
   assert L.setdefault((i,k),v)==v and edges.setdefault((i,k),w)==w
 assert set(walls.values())=={2}
 T={e for e,x in L.items() if x};tag,sg=check(K,T)
 assert tag=='ok' and len({L[e]*sg[e] for e in T})==1
 # Recompute from every graph vertex with an integer lift, no winding truncation.
 adj=defaultdict(list)
 for (x,y),w in edges.items():adj[x].append((y,w));adj[y].append((x,-w))
 best=15;witness=[]
 for x in adj:
  seen={(x,0)};q=deque([(x,0,0)])
  while q:
   v,z,d=q.popleft()
   if d+1>=best:break
   for u,w in adj[v]:
    a=(u,z+w)
    if a in seen:continue
    seen.add(a)
    if u==x and abs(z+w)==1:best=d+1;break
    q.append((u,z+w,d+1))
 assert best<15
 v=Counter(i for s in K for i in s)
 root,sw=stem.rsplit('_',1)
 record=next(a for a in csv.DictReader(open(root+'.csv')) if int(a['sweep'])==int(sw))
 assert (len(K),len(v),max(v.values()))==tuple(int(record[k]) for k in ('N4','N0','peak'))
 return dict(stem=stem,N4=len(K),N0=len(v),causal=True,period=best)
def adjacency(rows):
    walls={};star=defaultdict(list);adj=[[] for r in rows]
    for i,r in enumerate(rows):
        v=r[:5]
        for x in v:star[x].append(i)
        T=[(a,b) if s>0 else (b,a) for (a,b),s in zip(C(v,2),r[5:]) if s]
        for x in v:
            w=tuple(sorted(set(v)-{x}))
            s=int(all(b==x for a,b in T))-int(all(a==x for a,b in T))
            if w in walls:
                j,c=walls.pop(w);assert c==-s
                adj[i].append((j,s,w));adj[j].append((i,-s,w))
            else:walls[w]=(i,s)
    assert not walls
    height={}
    for x,ids in star.items():
        h={ids[0]:0};q=[ids[0]]
        for i in q:
            for j,s,f in adj[i]:
                if x not in f:continue
                if j not in h:h[j]=h[i]+s;q.append(j)
                else:assert h[j]==h[i]+s
        assert len(ids)==len(h)
        height[x]=h
    # Lift along the star from x's reference simplex to i and back to y's.
    E=defaultdict(dict)
    for i,r in enumerate(rows):
        for x,y in C(r[:5],2):
            z=height[x][i]-height[y][i]
            assert E[x].setdefault(y,z)==z and E[y].setdefault(x,-z)==-z
    root=next(iter(E));p={root:0};q=[root];D=0
    for x in q:
        for y,z in E[x].items():
            if y not in p:p[y]=p[x]+z;q.append(y)
            else:D=math.gcd(D,p[x]+z-p[y])
    assert D==10 and len(p)==len(E)
    A={x:[(y,(p[x]+z-p[y])//D) for y,z in edges.items()] for x,edges in E.items()}
    return A
