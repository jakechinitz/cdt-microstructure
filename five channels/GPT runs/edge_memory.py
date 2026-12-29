"""Inspect matched snapshots of neighbourhoods. All measures are post hoc diagnostics."""
import sys
sys.dont_write_bytecode=True
from turnover import *
def graph(n,s,leaders):
    v,t,j=load(path(n,s))
    mass=np.bincount(j.ravel())
    if leaders is None:leaders=list(map(int,v[mass.argsort()[::-1][:10]]))
    contacts={}
    for h in leaders:
        k=v.searchsorted(h)
        if k==len(v) or v[k]!=h:continue
        a=j[(j==k).any(axis=1)]
        e=Counter(map(int,v[a[a!=k]]))
        for o,deg in e.items():
            contacts[tuple(sorted((h,o)))]=deg
    return leaders,contacts,dict(zip(v.tolist(),t.tolist()))
def run(n):
    out=[]
    leaders=None
    for s in (0,150000):
        leaders,c,v=graph(n,s,leaders)
        if s==0:
            old=c
            ids=v
        else:
            assert all(ids[h]==v[h] for h in leaders)
    for kind in ['spatial','time','all']:
        for lo,hi in [(0,10**6),(0,20),(20,50),(50,100),(100,10**6)]:
            keys=[(i,k) for (i,k),d in old.items() if lo<=d<hi and (kind=='all' or (kind=='spatial')==(ids[i]==ids[k]))]
            present=[x for x in keys if x[0] in v and x[1] in v]
            same=[x for x in keys if x in c]
            out.append(dict(kind=kind,lo=lo,hi=hi,total=len(keys),present=len(present),same=len(same),still100=sum(c[k]>=100 for k in same),median_change=float(np.median([abs(c[k]-old[k]) for k in same])) if same else None))
    a=[k for k in old if old[k]>=100]
    b=[k for k in c if c[k]>=100]
    return dict(groups=out,old=len(a),new=len(b),old100_new100=len(set(a)&set(b)))
if __name__=='__main__':
    result={}
    for n in ['C15','C15B','C40','C40B','M64','R64']:
        r=run(n);result[n]=r
        print(n,[r[k] for k in ('old','new','old100_new100')],[(z['total'],z['present'],z['same'],z['still100']) for z in r['groups'] if z['kind']=='all' or z['lo']==100],flush=True)
    with (base/'edge_memory.json').open('x') as f:json.dump(result,f,indent=1)
