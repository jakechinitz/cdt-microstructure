from verify import read,check,facets
from itertools import combinations
import json,csv
def e(x,y):return (min(x,y),max(x,y))
def compatible(s,L,edge,val):
    g={}
    for a,b in combinations(s,2):
        q=val if (a,b)==edge else L[a,b]
        if q and (g.setdefault(a,-q)!=-q or g.setdefault(b,q)!=q):return False
    return g and all((val if (a,b)==edge else L[a,b]) or g.get(a,0)*g.get(b,0)!=-1 for a,b in combinations(s,2))
def count(path,core,cs,invs):
    assert not core
    K,T,L=read(path,True);stars=facets(K,1)
    z=dict(file=path,flips=len(cs),inverse=len(invs),true_inverse=0,compatible24=0,compatible_inv=0,legal24=0,legal_inv=0)
    def test(x,y,old,new,tag):
        edge=e(x,y);assert edge not in L
        for val in (-1,0,1):
            if all(compatible(s,L,edge,val) for s in new):
                z['compatible'+tag]+=1
                J=K.difference(old)|new
                U=(T&facets(J,2).keys())|({edge} if val else set())
                st,d=check(J,U)
                if st=='ok' and len({d[h]*(val if h==edge else L[h]) for h in U})==1:z['legal'+tag]+=1
    for x,y,w in cs:
        old={tuple(sorted(w+[i])) for i in (x,y)}
        assert old<=K
        new={tuple(sorted((*f,x,y))) for f in combinations(w,3)}
        test(x,y,old,new,'24')
    for x,y,m in invs:
        old=stars[m,]
        new={tuple(sorted((set(s)-{m})|{x,y})) for s in old}
        if len(new)*2!=len(old):continue
        z['true_inverse']+=1
        test(x,y,old,new,'_inv')
    return z
with open('shortcut.csv','x',newline='') as out:
    for i,line in enumerate(open('candidates.jsonl')):
        path,items=json.loads(line)
        z=count(path,*items)
        if not i:w=csv.DictWriter(out,fieldnames=z);w.writeheader()
        w.writerow(z);out.flush()
tot=list(csv.DictReader(open('shortcut.csv')))
print(len(tot),{k:sum(int(a[k]) for a in tot) for k in list(z)[1:]})
