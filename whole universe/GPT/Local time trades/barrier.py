from analyze_events import *
from collections import defaultdict
from scipy.optimize import milp,LinearConstraint,Bounds
def cycles(g,graph):
 K,T,L=graph;winding.read=lambda *_:graph
 bits=lengths(Path('snapshot'),True)[3]
 adj=defaultdict(set)
 for u,v in L:adj[u].add(v);adj[v].add(u)
 seen=set()
 for x in sorted(adj):
  for y in adj[x]:
   if y<=x:continue
   p=bits.get(edge(x,y),0)
   if g==3:
    for a in adj[x]&adj[y]:
     if a>y and p^bits.get(edge(x,a),0)^bits.get(edge(y,a),0):seen.add(frozenset([x,y,a]))
   else:
    for z in adj[y]:
     if z<=x:continue
     r=p^bits.get(edge(y,z),0)
     for a in adj[x]&adj[z]:
      if a>y and r^bits.get(edge(x,a),0)^bits.get(edge(z,a),0):seen.add(frozenset([x,y,z,a]))
 assert seen
 return seen
def minimum(S):
 # Exact bounded search for a minimum set of vertices meeting every support.
 def cover(Z,n):
  if not Z:return []
  if not n:return
  f=Counter(x for z in Z for x in z)
  if max(f.values())*n<len(Z):return
  packing=set();p=0
  for z in Z:
   if z.isdisjoint(packing):
    p+=1;packing.update(z)
    if p>n:return
  branch=min(Z,key=lambda z:sum(f[v] for v in z))
  for x in sorted(branch,key=f.get,reverse=True):
   a=cover([z for z in Z if x not in z],n-1)
   if a is not None:return [x]+a
 for i in range(1,2):
  ans=cover(list(S),i)
  if ans is not None:return ans
 # Binary covering for unusually large cases. Verify the certificate.
 vs=sorted(set().union(*S));A=np.array([[int(x in z) for x in vs] for z in S])
 m=milp(np.ones(len(vs)),integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(A,1,np.inf),options={'mip_rel_gap':0})
 assert m.success and min(A@np.rint(m.x))>=1
 return [vs[i] for i in np.where(m.x>.5)[0]]
with open('obstructions_exact.csv','x',newline='',buffering=1) as out:
 w=csv.writer(out)
 w.writerow(['s','sweep','attempt','before','after','n_supports','avoid_both','core','min_hit','witness'])
 for s in (0,3):
  rr=list(csv.DictReader(open(f'events{s}.csv')))
  hist=Counter();avoid=0
  with open(f'back{s}.bin','rb') as f:
   for row in rr:
    z=f.read(32);G=unpack(f);H=unpack(f);unpack(f)
    g=int(row['old']);g1=int(row['new']);x=int(row['x']);y=int(row['y'])
    if s==3 and g==g1 and g!=3:continue
    graph=H if g<=g1 else G
    S=cycles(min(g,g1),graph)
    core=set.intersection(*map(set,S))
    num=sum(1 for a in S if a.isdisjoint([x,y]))
    a=minimum(S) if s==0 or not g==g1 else []
    if g!=g1:assert not num and x in core
    w.writerow([s,row['sweep'],row['attempt'],g,g1,len(S),num,' '.join(map(str,sorted(core))),len(a) if a else '', ' '.join(map(str,sorted(a)))])
    if num:avoid+=1
    hist[len(a) if s==0 else tuple(sorted(core))]+=1
  print(s,avoid,hist.most_common(6),flush=True)
