from read_sample import *
from causal import dirty_faces
K,T,old=read('../../Free webs 2026-12-26/Whole universe/web1000.txt',True)
def d(i,j):return old[i,j] if i<j else -old[j,i]
m=max(set().union(*K))+1
with open('risk.csv','x',newline='') as out:
    for k in (2,3):
        for f,s in facets(K,k).items():
            V=sorted(set().union(*s))
            new={tuple(sorted((set(q)-{v})|{m})) for q in s for v in f}
            if not (len(s)<=40 and len(facets(s,2))<=64<len(facets(new,2))):continue
            U=T-{f};J=(K-set(s))|new
            L=[dict((j,0 if j==i else d(i,j)) for j in V) for i in f]
            if k==2 and f in T:L.append({j:(-d(*f) if j==f[0] else d(*f) if j==f[1] else 0) for j in V})
            good=[]
            for i,label in enumerate(L):
                A=U|{(v,m) for v,x in label.items() if x}
                if any(not split(c,A) for c in new):continue
                tag,sg=check(J,A,dirty=dirty_faces(new|set(s)))
                if tag!='ok':continue
                sign={sg[e]*old[e] for e in U}
                if len(sign)!=1:continue
                r=next(iter(sign))
                if all(-r*sg.get((v,m),0)==q for v,q in label.items()):
                    assert check(J,A)[0]=='ok'
                    good.append(str(i))
            z=dict(k=k,face=str(f),count=len(s),oldedges=len(facets(s,2)),newedges=len(facets(new,2)),valid=' '.join(good))
            if not out.tell():w=csv.DictWriter(out,fieldnames=z);w.writeheader()
            w.writerow(z);out.flush()
            if good:print(z,flush=True)
