from measure import *
from bridge import odd
import json
def donors(K,d):
 for (y,),a in facets(K,1).items():
  if len(a)!=8:continue
  U=set().union(*a)-{y}
  if len(U)!=6:continue
  F=tuple(sorted(x for x in U if sg(d,x,y)==0))
  if len(F)!=4 or any(e in d for e in C(F,2)) or F in facets(K,4):continue
  E=U-set(F)
  if {sg(d,y,x) for x in E}!={1,-1}:continue
  Z={tuple(sorted((*F,x))) for x in E}
  if any(sg(d,u,x)!=sg(d,y,x) for u in F for x in E):continue
  if {tuple(sorted((*s,x,y))) for x in E for s in C(F,3)}!=set(a):continue
  yield y,F,(K-set(a))|Z,{e:v for e,v in d.items() if y not in e}
def price(K,d,x):
 v=facets(K,1)[x,];colors,tri,co=parts(v,x,d)
 for b in [-1,1]:
  if not colors:continue
  P={s for s in co if (colors[co[s]] or b)>0}
  m=sum((u in P)!=(v in P) for f,u,v in tri)
  yield b,m,P
def audit_site(s):
 root=Path('../Time circle moves')
 p=json.load(open(root/f'bridge{s}.json'));K,d=data(root/p['source'])
 V=list(donors(K,d));print('start',s,'donors',[(y,F) for y,F,*_ in V])
 for x,*_ in p['sequence']:
  items=[]
  for y,F,Q,D in V:
   if y==x:continue
   hops=0 if x in F else 1 if any(edge(x,v) in facets(Q,2) for v in F) else 2
   for b,m,A in price(Q,D,x):
    if m!=6:continue
    J,D1=tent(Q,D,x,A.__contains__)
    assert verify(J,D1)[0]=='ok'
    items.append((y,hops,b,odd(J,D1)['shortest']))
  print('receiver',x,'price',[m for _,m,_ in price(K,d,x)],'offers',items)
if __name__=='__main__':
 for s in (0,3,6):audit_site(s)
