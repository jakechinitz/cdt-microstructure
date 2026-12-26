"""Optional regeneration from existing checked local data. The simulation uses only the CSV."""
from face_clock_check import *
import csv
from pathlib import Path
d=getdata()
names=ix.copy()
sizes=[len(s)//2 for s in [*L.values(),*M.values(),*B.values()]]
aut=autos.copy()
for i,s,p,b in d:
    for k,j,a in s+p:
        if j not in names:
            names[j]=len(names)
            sizes.append(30 if len(k)>2 else 40)
        aut[j]=a
assert ix[en]==1
rows={i:([(k,j,aut[j]) for k,j in swaps.get(i,[])],[(k,j,aut[j]) for k,t,j in {**U,**up}[i]],[]) for i in [*L,*M]}
rows.update({i:(s,p,b) for i,s,p,b in d})
routes=[]
for i,(s,p,b) in rows.items():
    for change,ls in enumerate([s,p]):
        for j,a in Counter(z for _,z,_ in ls).items():
            u,v=names[i],names[j]
            assert sizes[v]-sizes[u]==10*change,(u,v,sizes[v],change)
            assert u!=v
            if u>v:continue
            r,rem=divmod(a*aut[j],aut[i])
            assert not rem and r>0
            if j in rows:
                if not change: assert r==sum(y==i for _,y,_ in rows[j][0])
                elif j==en:assert r==6
                else:assert r==3*sum(y==i for _,y in rows[j][2])
            routes.append((u,v,sizes[u],sizes[v],a,r))
print('class distribution',Counter(sizes),'route counts',Counter((n,m,v>=174) for u,v,n,m,a,b in routes))
assert len(sizes)==6377 and set(range(len(sizes)))==set(x for row in routes for x in row[:2])
print([r for r in routes if 1 in r[:2]])
with Path('four_graph.csv').open('x',newline='') as f:
    w=csv.writer(f);w.writerow('u v Nu Nv forward reverse'.split());w.writerows(sorted(routes))
