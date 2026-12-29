from tent import *
def parts(star,x,d):
 a=defaultdict(list);tri=[];col={}
 for s in star:
  v=tuple(i for i in s if i!=x)
  col[v]=next((sg(d,x,i) for i in v if sg(d,x,i)),0)
  for f in C(v,3):a[f].append(v)
 if 1 not in col.values() or -1 not in col.values():return [],[],[]
 adj=defaultdict(set)
 for f,(p,q) in a.items():
  if any(sg(d,x,i) for i in f) or any(sg(d,i,j) for i,j in C(f,2)):
   adj[p].add(q);adj[q].add(p)
  else:tri.append((f,p,q))
 co={};colors=[];nil=0
 for v in col:
  if v in co:continue
  z=len(colors);co[v]=z;todo=[v];seen=set()
  for s in todo:
   if col[s]:seen.add(col[s])
   for q in adj[s]:
    if q not in co:co[q]=z;todo.append(q)
  if len(seen)>1:return [],[],[]
  colors.append(next(iter(seen)) if seen else 0)
 return colors,tri,co
def splits(star,x,d):
 colors,tri,co=parts(star,x,d)
 if not colors:return
 ns=[j for j,c in enumerate(colors) if not c]
 if len(ns)>10:return
 for bits in it.product((-1,1),repeat=len(ns)):
  for j,c in zip(ns,bits):colors[j]=c
  a=[f for f,p,q in tri if colors[co[p]]!=colors[co[q]]]
  if not a:continue
  links=facets(a,2)
  if any(len(s)!=2 for s in links.values()):continue
  if len(set().union(*a))-len(links)+len(a)!=2:continue
  yield set(s for s in co if colors[co[s]]>0),len(a)
def data(path):
 K,T,L=read(path,True);d={e:L[e] for e in T}
 return K,d
def audit(path):
 K,d=data(path)
 z=Counter();nt=Counter()
 for (x,),star in facets(K,1).items():
  a=parts(star,x,d)[0];nt[len(a)]+=1
  for side,n in splits(star,x,d):z[n]+=1
 print(path.name,len(K),len(facets(K,1)),nt,sum(z.values()),'sizes',z.most_common(8),flush=True)
if __name__=='__main__':
 for t in [512,2048,8192]:
  for s in [0,3,6]:audit(Path('../Corrected universe screen')/f'n{t}_{s}_b0.txt')
