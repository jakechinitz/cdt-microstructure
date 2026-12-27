from transplant import *
from choices import alternatives
def autos(w,S):
    for p in perms:
        if set(move(m,p) for m in S)!=set(S):continue
        def rot(v):
            return tuple(v[k] for k in p)
        I=tuple(w.ix[rot(v),rot(t)] for v,t in w.id)
        assert all(w.out[I[i],f]==(None if w.out[i,p[f]] is None else I[w.out[i,p[f]]]) for i in range(len(I)) for f in range(4))
        assert np.array_equal(w.tick,w.tick[list(I)])
        yield I
def ren(T,I):return {tuple(sorted(I[i] for i in t)) for t in T}
def symmetry(T,group):
    Z=set(T)
    return sum(ren(Z,i)==Z for i in group)
def lookup(S,R=4.):
    w=Patch(S,R);P=w.pieces()
    if S==(1,2,3):
        z=json.load(open('pair.json'))
        Q=apply(w,P,Patch(S,3.4),z['old'],z['new'])
    else:
        a=next((old,new) for r,A,old,new in map(json.loads,open('witnesses.jsonl')) if tuple(A)==S and r==4)
        Q=apply(w,P,w if R==4 else Patch(S,4.),*a)
    return w,P,Q
def check_actions(w,P,Q,base):
    a=analyze(w,P,Q)
    bd,L,h=measures(w,base)
    t,m,_=measures(w,Q)
    assert bd==t and L==m
    return {k:float(a[k]-h[k]) for k in ('interior','boundary','total','volume')}
def symflips(w,P,Q,group):
    for A,B in alternatives(w,Q):
        pairs={(frozenset(ren(A,i)),frozenset(ren(B,i))) for i in group}
        old=set.union(*(set(a) for a,b in pairs))
        new=set.union(*(set(b) for a,b in pairs))
        if len(old)!=2*len(pairs) or len(new)!=4*len(pairs) or len({tuple(sorted(set.intersection(*map(set,b)))) for a,b in pairs})!=len(pairs):continue
        if not old<=set(Q) or new&set(Q):continue
        U=sorted((set(Q)-old)|new)
        assert symmetry(U,group)==len(group)
        try:z=check_actions(w,P,U,Q)
        except AssertionError:continue
        if abs(z['total'])>1e-7:
            yield dict(removed=sorted(old),added=sorted(new),**z)
def run():
    with open('orbit_checks.jsonl','x') as out:
        for S in [(1,2),(1,2,4),(1,2,4,8),(1,2,3,4),(1,2,3),(1,2,3,4,5),(1,2,3,4,8),(),(1,)]:
            w,P,Q=lookup(S)
            group=list(autos(w,S))
            def inspect(Q,tag):
                row=dict(S=S,tag=tag,group=len(group),initial=symmetry(P,group),preserved=symmetry(Q,group),removed=len(set(P)-set(Q)),created=len(set(Q)-set(P)))
                print(row,flush=True)
                if row['preserved']==len(group):
                    v=next(symflips(w,P,Q,group),None)
                    if v:row['orbit_flip']=v;print('orbit changes',len(v['added']),v['total'],flush=True)
                out.write(json.dumps(row)+'\n');out.flush()
            inspect(Q,'reference')
            if S==(1,2,3,4):
                x=next(z for z in map(json.loads,open('transfers.jsonl')) if tuple(z['S'])==S and z['source']==3.4)
                inspect(apply(w,P,w,x['old'],x['new']),'second')
if __name__=='__main__':run()
