from seams import *
from winding import csr_matrix,shortest_path,np
import winding,math,json
# Construct a diagnostic route. This is not the sampler proposal.
def odd(K,d):
 old=winding.read
 try:
  winding.read=lambda *_:(K,set(d),{e:d.get(e,0) for s in K for e in C(s,2)})
  return lengths(Path('trial'))
 finally:winding.read=old
def find(path):
 K,T,L,B=lengths(path,True);d={e:v for e,v in L.items() if v}
 ids=sorted(set().union(*K));a={v:i for i,v in enumerate(ids)};n=len(ids)
 row=[];col=[]
 for i,j in L:
  for s in (0,1):
   row.append(a[i]+n*s);col.append(a[j]+n*(s^B.get((i,j),0)))
 G=csr_matrix((np.ones(len(row)),(row,col)),shape=(2*n,2*n))
 D=shortest_path(G,directed=False,unweighted=True,method='D')
 g=int(np.min(D[range(n),np.arange(n)+n]))
 costs={}
 for (x,),st in facets(K,1).items():
  c,_,_=parts(st,x,d)
  if not c:continue
  options=list(splits(st,x,d))
  if options:costs[x]=min(s for _,s in options)
 # Every shortest loop meets the support of every gauge representative.
 # Optimize representative by trying breadth-first spanning trees.
 best={}
 for i in range(n):
  spin=(D[i,:n]>D[i,n:]).astype(int)
  cross=[(x,y) for (x,y) in L if (B.get((x,y),0)^spin[a[x]]^spin[a[y]]) and D[a[x],a[y]+n*(1^B.get((x,y),0))]==g-1]
  for rule in (0,1,2):
   sel=set()
   for x,y in cross:
    if x in sel or y in sel:continue
    if rule==0:sel.add(min((x,y),key=lambda u:costs.get(u,999)))
    else:sel.add(x if L[x,y]==(1 if rule==1 else -1) else y)
   best[tuple(sorted(sel))]=sum(costs.get(u,999) for u in sel)
 print(path.name,'g',g,'cut sites',len(best),flush=True)
 for key in sorted(best,key=best.get)[:8]:
  for flip in (-1,1):
   J,D0=K,d;seq=[]
   for x in key:
    c,_,co=parts(facets(J,1)[x,],x,D0)
    if not c:break
    P={s for s in co if (c[co[s]] or flip)>0}
    V,H=tent(J,D0,x,P.__contains__)
    if verify(V,H,dirty_faces(V^J))[0]!='ok':break
    seq.append([x,flip,1+max(max(s) for s in J)])
    J,D0=V,H
   r=odd(J,D0)
   if r['shortest']>g:
    assert verify(J,D0)[0]=='ok'
    m=len(J)-len(K)
    print('found',len(seq),m,r,flush=True)
    return dict(source=path.name,prior=g,after=r['shortest'],directed=r['timelike_loop'],sequence=seq,change=m,logW=math.log(4)*len(seq)-.8*m-.0005*((len(J)-512)**2-(len(K)-512)**2))
 return dict(source=path.name,prior=g)
if __name__=='__main__':
 for s in (0,3,6):
  z=find(Path(f'old512_{s}_4000_r12_4000.txt'))
  with open(f'bridge{s}.json','x') as f:json.dump(z,f)
  if 'sequence' in z:
   with open(f'bridge{s}.in','x') as f:
    for x in z['sequence']:print(*x,file=f)
