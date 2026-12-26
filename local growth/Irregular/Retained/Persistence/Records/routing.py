"""Closest newborn routing by a deterministic multi-source wave on the
post-split ports. Each old site contributes one record. Records remain
untouched at their destinations after this split. No source IDs in packets:
reverse the same fixed slot permutation, given the masks and port order."""
from amplitude import *
@njit
def plan(adj,born):
    n=len(adj)
    order=np.empty(n,np.int32);depth=np.full(n,-1,np.int32)
    load=np.ones(n,np.int32)
    to=np.full(n,-1,np.int32)
    end=0
    for i in range(n):
        if born[i]:
            order[end]=i;end+=1;depth[i]=0;load[i]=0
    nnew=end
    for j in range(n):
        assert j<end
        u=order[j]
        for v in adj[u]:
            if depth[v]<0:
                depth[v]=depth[u]+1;order[end]=v;end+=1
    # assign each older site to a next lower depth, balancing subtree loads
    for i in range(n-1,nnew-1,-1):
        u=order[i]
        best=-1
        for v in adj[u]:
            if depth[v]+1==depth[u] and (best<0 or load[v]<load[best]):best=v
        assert best>=0
        to[u]=best;load[best]+=load[u]
    # DFS intervals via nested offsets. Oldest record on a branch travels
    # first, followed by the children in a fixed order.
    t=load.copy();start=np.zeros(n,np.int32);root=np.full(n,-1,np.int32)
    for i in range(nnew):root[order[i]]=order[i]
    for u in order:
        if born[u]:continue
        v=to[u];root[u]=root[v];t[v]-=load[u]
        start[u]=start[v]+t[v]
    return to,root,start,depth,load
def route(g,a,m):
    base=(m&~a).ravel()[g.parent]&(g.sub!=0)
    born=np.tile(base,2)
    to,owner,slot,dep,load=plan(g.adj,born)
    ix=np.flatnonzero(~born)
    assert np.array_equal(np.flatnonzero(born),np.flatnonzero(dep==0))
    assert np.all(born[owner[ix]])
    capacity=int(load[born].max())
    addr=owner[ix].astype(np.int64)*capacity+slot[ix]
    assert np.all(slot[ix]<capacity) and np.all(slot[ix]>=0)
    assert len(np.unique(addr))==len(ix)
    labels=np.cumsum(born,dtype=np.int32)-1
    destinations=labels[owner[ix]]*capacity+slot[ix]
    # Each vertex has one local record ready at t=1. Any incoming subtree
    # sends one record each round, so concatenating subtrees never stalls.
    # The nth record at u is ready for round n since u goes first.
    return destinations,dict(old=len(ix),born=int(born.sum()),post=len(dep),maxdepth=int(dep.max()),worst_slot=capacity,
        maxedge=int(load[~born].max()),hops=int(dep.sum()),min_slots=int(np.ceil(len(ix)/born.sum())),
        necessary_real_defect=int(np.ceil((len(ix)-1)/born.sum())))
def build(n,seed,r):
    op=Update(coeff());prev=np.zeros((n,)*3,bool);op(prev,settings)
    rows=[]
    for m in fronts(n,seed,r):
        g=op(m,settings)
        addr,d=route(g,prev,m);prev=m
        print(n,r,d,flush=True);rows.append(d)
        del g,addr;gc.collect()
    return rows
if __name__=='__main__':
    o=dest('routes')
    for rule in ('threshold','seed'):
        save(o/(rule+'.json'),build(45,1206,rule))
