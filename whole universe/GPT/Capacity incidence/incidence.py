from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations as C
import csv,sys
old=Path('../Counting control')
def inspect(p):
    W=Counter();tri=set();K=Counter();A=set()
    lines=p.read_text().splitlines()
    for line in lines:
        z=tuple(map(int,line.split()));q=z[:5];T={tuple(sorted(e)) for e,v in zip(C(q,2),z[5:]) if v}
        u=tuple(sorted(q));A.add(u)
        left=sum(any(i in e for e in T) for i in u)
        K[{(2,1):11,(3,2):12,(4,3):13,(5,4):14,(4,4):22,(5,6):23}[left,len(T)]]+=1
        for f in C(u,4):
            if T.isdisjoint(C(f,2)):W[f]+=1
        for f in C(u,3):
            if T.isdisjoint(C(f,2)):tri.add(f)
    assert set(W.values())=={2} and len(lines)==len(A)
    assert 2*len(W)==2*K[11]+K[12]+K[13]+K[14]
    adj=defaultdict(list)
    for t in W:
        for f in C(t,3):adj[f].append(t)
    assert set(adj)<=tri
    types=Counter(len(adj[f]) for f in tri)
    assert sum(k*n for k,n in types.items())==4*len(W)
    good={t for t in W if all(len(adj[f])==2 for f in C(t,3))}
    done=set();closed=[]
    for t in W:
        if t in done:continue
        q=[t];done.add(t)
        for u in q:
            for f in C(u,3):
                for g in adj[f]:
                    if g not in done:done.add(g);q.append(g)
        if good.issuperset(q):closed.append(len(q))
    assert sum(len(adj[f]) for f in tri)==4*len(W)
    return dict(web=p.stem,n4=len(A),cells=len(W),spatial=len(tri),unused=types[0],one=types[1],two=types[2],many=len(tri)-types[0]-types[1]-types[2],good=len(good),paired_components=len(closed),paired_cells=sum(closed),hist=str(sorted(types.items())),**{'K'+str(k):K[k] for k in [11,12,13,14,22,23]})
if __name__=='__main__':
    rows=[inspect(p) for p in sorted(old.glob('r*_*_*.txt')) if p.stem.endswith(('_0','_6000'))]
    assert len(rows)==24
    for r in rows:
        if r['web'].endswith('_0'):assert r['paired_cells']==r['cells'] and r['unused']==0
        if r['web'].endswith('_6000') or r['web'].startswith('r0') and 'off' in r['web']:
            print(*(r[k] for k in 'web cells spatial unused one two many good paired_components paired_cells'.split()))
    with open('incidence.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
