"""Exhaust the 64 local neighbour masks and audit two simultaneous broadcasts."""
from topology import *
def pipeline(code):
    a=blocks(code).toarray()
    root=[0,27];N=len(a)
    assert a[0,27]==a[27,0]==1
    owner=[None]*N;depth=[0]*N;edges=[];todo=root[:]
    owner[0]=0;owner[27]=1
    for i in todo:
        for j in np.flatnonzero(a[i]):
            if owner[j] is None:
                todo.append(j);owner[j]=owner[i];depth[j]=depth[i]+1;edges.append((i,j))
    assert len(todo)==54
    # Rounds have read-before-write semantics. For the first eight,
    # the roots exchange and simultaneously broadcast their own data.
    # Each branch then carries the other eight in the same order.
    received=[set() for i in range(N)]
    for i,k in enumerate(root):received[k]=set(range(8*i,8*i+8))
    for tick in range(1,16+max(depth)):
        msgs={}
        if tick<=8:
            msgs[0,27]=tick-1;msgs[27,0]=tick-1+8
        for v,w in edges:
            idx=tick-depth[w]
            if 0<=idx<16:
                assert (v,w) not in msgs
                msgs[v,w]=(idx+8*owner[w])%16
        for (v,w),x in msgs.items():assert x in received[v] and a[v,w]==1
        for (v,w),x in msgs.items():received[w].add(x)
    assert all(len(x)==16 for x in received)
    return 26+15+max(depth)
if __name__=='__main__':
    cost=[pipeline(code) for code in range(64)]
    print(Counter(cost))
    out=result('account')
    save(out/'templates.json',cost)
    rows=[]
    for path in sorted(home.glob('fresh_*/*.json')):
        data=json.loads(path.read_text());n=data['n'];old=np.zeros((n,)*3,bool);extra=[]
        for m in fronts(n,data['seed'],data['rule']):
            extra.append(max(cost[i] for i in set(codes(m)[m&~old])))
            old=m
        d=dict(case=path.stem,force=data['force_calls'],split=extra,scalar=data['force_calls']+sum(extra),
           end=data['rows'][-1]['error'],peak=data['peak'],geometry_position_only=24*6*(data['settings'][1]+1)*(3 if old.all() else 4))
        print(d);rows.append(d)
    save(out/'totals.json',rows)
