"""Compare one repeated proposal with four decisions on the first successors.
Inputs are geometry only. No additional records are attached to procedure names.
"""
from extract import *
here=Path(__file__).resolve().parent
from pile_check import sequential
def continued(E,site,i):
    def top(v):
        while E[v][i] and E[v][i][1][i]:
            v=E[v][i]
        return v
    assert top(site)==site
    todo=[site];known={site}
    for a in todo:
        for k in I:
            if k==i or E[a][k] is None:continue
            b=top(E[a][k])
            if b not in known:known.add(b);todo.append(b)
    Y={v:(v[0],inc(v[1],i)) for v in todo}
    for a in todo:
        z=E[a].copy()
        for k,b in enumerate(z):
            if k==i or b is None:continue
            r=E[b][i]
            z[k]=r if r and r[1][i] else Y[b]
        assert Y[a] not in E
        E[Y[a]]=z
    for a in todo:E[a][i]=Y[a]
def relay():
    E=sequential(4,21,[(o,I)])
    two=sequential(4,21,[(o,I),(o,I)])
    children=E[o,zero]
    for perm in perms:
        A={k:v.copy() for k,v in E.items()}
        for j in perm:continued(A,children[j],j)
        assert A==two
    return dict(orders=len(perms),vertices=len(two),arrows=sum(x is not None for v in two.values() for x in v))
def prefix(w,lim):
    t=w.ticks()
    ind=Counter(w.arrows.values())
    events=Counter(t.values())
    active={w.pts[v]:t[v] for v in t if t[v]<=lim}
    edges={(w.pts[v],i,w.pts[u]) for (v,i),u in w.arrows.items() if t[u]<=lim}
    flags={tuple(w.pts[u] for u in f) for f,p in w.P if t[f[-1]]<=lim}
    faces=set()
    for f,p in w.P:
        a=tuple(w.pts[u] for u in f if t[u]<=lim)
        if 2<=len(a)<5:faces.add(a)
    for f in flags:
        for j in I:faces.discard(f[:j+1])
    for f in list(faces):
        for j in range(1,len(f)):faces.discard(f[:j])
    return active,edges,flags,faces
def local(w):
    t=w.ticks()
    inc=Counter(w.arrows.values());o1=w.out if hasattr(w,'out') else w.arrows
    relay=Counter();heads=Counter()
    ino={b:i for (a,i),b in o1.items() if inc[b]==1}
    for (a,i),b in o1.items():
        if t[b]>w.T-5:continue
        if inc[b]==1:
            heads[t[b]]+=1
            if inc[a]==1 and ino[a]==i:relay[t[b]]+=1
    return dict(relays=sorted(relay.items()),heads=sorted(heads.items()))
if __name__=='__main__':
    rec=dict(sequential=relay(),cases=[])
    a=History(4,25,[o])
    for name,B in [('single',[o]),('double',[o,o]),('triple',[o]*3),('overlap',[o,(2,1,3,11)]),('adjacent',[o,(1,0,0,9)])]+[(str(d),[o,(*d[:3],8)]) for d in classes(4) if any(d)]:
        b=a if name=='single' else History(4,36,B)
        r=local(b);r['name']=name
        if name in ('double','triple'):
            r['prefix']={l:[x==y for x,y in zip(prefix(a,l),prefix(b,l))] for l in range(7,11)}
        rec['cases'].append(r);print(name,r,flush=True)
        del b;gc.collect()
    with (here/datetime.now().strftime('births_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(rec,f,indent=2)
