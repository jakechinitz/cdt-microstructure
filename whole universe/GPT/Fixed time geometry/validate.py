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
 assert best==10
 v=Counter(i for s in K for i in s)
 root,sw=stem.rsplit('_',1)
 record=next(a for a in csv.DictReader(open(root+'.csv')) if int(a['sweep'])==int(sw))
 assert (len(K),len(v),max(v.values()))==tuple(int(record[k]) for k in ('N4','N0','peak'))
 return dict(stem=stem,N4=len(K),N0=len(v),causal=True,period=best)
def frames():
 return sorted([p.stem for p in Path().glob('u*.wind') if not p.stem.endswith('_0_0')]+[f'u{t}_{s}_1200_0_0' for t in ts for s in ['thin','spread']])
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 prev={a['stem'] for a in csv.DictReader(open('pilot.csv'))}
 ref=frames()
 with ProcessPoolExecutor(2) as pool:
  jobs=[pool.submit(verify,s) for s in ref]
  results=[solve(s) for s in ref if s not in prev]
  save('clock_checks.csv',results)
  save('geometry_checks.csv',[job.result() for job in jobs])
 print('verified',len(jobs))
