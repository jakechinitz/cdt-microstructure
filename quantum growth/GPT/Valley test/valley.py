from audit_pair import *
from contextlib import redirect_stdout
O,P,L,D=[(0,x,y,0) for x,y in [(0,0),(1,0),(0,1),(1,1)]]
def build_web(code,R=3.4):
    if code.startswith('same'):
        tip=(0,2,0,0)
        next_anchor=(0,2,1,0)
        selected=[O,P,L]+([D] if code[4]=='v' else [tip])
        if code[5]=='1':selected.append(next_anchor)
        z=Web([(0,selected)],R,bounds=[O,P,L,D,tip,next_anchor])
        assert z.tick[z.ix[selected[3],h(1)]]==3
        return z
    o,p,l,d=map(int,code[:4])
    links={}
    # optional continuation on the other side of an insertion.
    if 'a' in code:
        assert (o,p)==(1,2)
        links[O,h(1),1]=P,h(2)
    if 'b' in code:
        assert (p,d)==(2,1)
        links[P,h(1),2]=None
        links[P,h(2),2]=D,h(1)
    places=[(0,[x]) for x,n in zip([O,P,L,D],[o,p,l,d]) for _ in range(n)]
    z=Web(places,R,routes=links,bounds=[O,P,L,D])
    assert all(z.tick[i]<z.tick[j] for (i,f),j in z.out.items() if j is not None)
    assert max(map(len,z.pv.values()))<=4 and max(map(len,z.nb))<=4
    return z
def solve(code,rad,cut,seed,R=3.4):
    name=f'{code}_{rad}_{cut}_{seed}_{R}'
    w=build_web(code,R)
    M=w.pieces()
    a,b=w.isok(M)
    print(name,len(M),sum(~a),sum(~b),flush=True)
    if a.all() and b.all():
        Q=M
    else:
        Q=fill(w,M,rad,cut,limit=12,seed=seed)
    if Q:
        z=verify(w,M,Q)
        bd,edges,data=measures(w,Q)
        assert data['disjoint_rings']==0
        print('verified',len(Q),len(bd),'angle',data['total'],'interior',data['interior'],'V',data['volume'],flush=True)
        with open(name+'.json','x') as f:json.dump(dict(code=code,R=R,P=M,Q=Q,audit=z,metric=data),f)
if __name__=='__main__':
    for task in sys.argv[1:]:
        code,r,c,s,*R=task.split('_')
        solve(code,float(r),float(c),int(s),*(float(x) for x in R))
