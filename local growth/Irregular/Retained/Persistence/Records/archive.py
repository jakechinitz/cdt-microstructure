"""Lossless split records. All slot locations and timing depend on the masks,
not the field. Two directed words per FP64 field + momentum record."""
from routing import *
from four import four

def tree():
    T=blocks(63).toarray();order=[27];src={27:-1};depth={27:0}
    for i in order:
        for j in np.flatnonzero(T[i]):
            if j not in src:
                src[j]=i;order.append(j);depth[j]=depth[i]+1
    assert len(order)==54
    return order,src,depth
def spread(g,m,old):
    bornbase=(m&~old).ravel()
    born=np.tile(bornbase[g.parent]&(g.sub!=0),2)
    to,owner,slot,depth,load=plan(g.adj,born)
    peak=int(load[~born].max());maxdepth=int(depth.max())
    assert np.all(born[owner])
    # Block index and within-block offset at each of the 54 possible sinks.
    ids=g.anchor[bornbase,None]+np.arange(27)
    ids=np.column_stack((ids,ids+g.N))
    count=load[ids];count[:,[0,27]]=0
    totals=count.sum(1)
    assert totals.sum()==(~born).sum()
    costinc=int(load[born].max())
    per=(totals+51)//52
    # Each new block gathers to its central B0 then deals to new sites.
    # All blocks run simultaneously. Each subtree sends its own stream
    # after its descendants, with deterministic offsets and no headers.
    order,src,dep=tree()
    up=count.copy()
    for i in order[:0:-1]:up[:,src[i]]+=up[:,i]
    assert np.array_equal(up[:,27],totals)
    # A safe serial-by-depth bound and a tighter pipelined bound: after
    # aligning readiness by height, each nonempty subtree can send one
    # word per round until empty. Down is the reverse tree gather.
    down=np.zeros_like(count)
    # Assign to the 52 sites in numeric order, at most per records each
    for k,i in enumerate([u for u in range(54) if u not in (0,27)]):
        down[:,i]=np.minimum(per,np.maximum(0,totals-per*k))
    for i in order[:0:-1]:down[:,src[i]]+=down[:,i]
    assert np.array_equal(down[:,27],totals)
    def latency(d):
        return max(dep.values())-1+2*int(d[:,order[1:]].max())
    # Old surviving sites occur in the original order. Validate before
    # using the old array index as its source in this permutation.
    base=(np.cumsum(1+26*old.ravel())-(1+26*old.ravel())).astype(np.int32)
    remain=~born[:g.N]
    assert np.array_equal(base[g.parent[remain]]+g.sub[remain],np.arange(int(remain.sum())))
    del base,remain,to,depth,up,down
    offsets=(np.cumsum(count,axis=1,dtype=np.int32)-count)
    owner0=owner[~born];sink=owner0%g.N
    i=np.cumsum(bornbase,dtype=np.int32)[g.parent[sink]]-1
    k=g.sub[sink]+27*(owner0>=g.N)
    index=offsets[i,k]+slot[~born]
    assert np.all((index>=0)&(index<totals[i]))
    # rank determines the destination child and its local slot
    child=index//per[i];subslot=index%per[i]
    assert np.all(child<52)
    ranks=np.cumsum(totals)-totals
    addr=(ranks[i]+child*per[i]+subslot).astype(np.int32)
    assert np.all(np.bincount(addr,minlength=len(addr))==1)
    return addr,dict(old=len(addr),born=int(born.sum()),blocks=len(ids),max_nearest=costinc,
        max_block=int(totals.max()),max_slots=int(per.max()),max_distance=maxdepth,
        route=2*peak,collect=latency_parent(count,order,src,dep),deal=latency_parent_dest(totals,per,order,src,dep))
def latency_parent(d,order,src,dep):
    v=d.copy()
    for i in order[:0:-1]:v[:,src[i]]+=v[:,i]
    return max(dep.values())-1+2*int(v[:,order[1:]].max())
def latency_parent_dest(total,per,order,src,dep):
    d=np.zeros((len(total),54),np.int32)
    for k,i in enumerate([u for u in range(54) if u not in (0,27)]):
        d[:,i]=np.minimum(per,np.maximum(0,total-per*k))
    return latency_parent(d,order,src,dep)
def blockcheck(n,rule,seed):
    prev=np.zeros((n,)*3,bool)
    op=Update(coeff());op(prev,settings)
    rows=[];rng=np.random.default_rng(2026)
    for j,m in enumerate(fronts(n,seed,rule)):
        g=op(m,settings)
        addr,d=spread(g,m,prev)
        x=rng.bit_generator.random_raw((2,len(addr)))
        rec=np.zeros_like(x);rec[:,addr]=x
        assert np.array_equal(rec[:,addr],x)
        # XOR the computed output into a second register, then erase it by replay.
        d['inverse_bits']=128*len(addr)
        d['extra_rounds']=d['route']+d['collect']+d['deal']
        print(n,rule,j,d['max_slots'],d['max_block'],d['extra_rounds'],flush=True)
        rows.append(d);prev=m
        del g,x,addr,rec;gc.collect()
    return rows
if __name__=='__main__':
    o=dest('distributed')
    for rule in ['threshold','seed']:
        save(o/(rule+'.json'),blockcheck(45,rule,1206))
