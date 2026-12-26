"""Schedule checkpoint words using the unused direction of each geometry round.
Only the original 2n^3 survivors relay data. Any other site is a sink.
Word identities in the diagnostic trace are reconstructed by rerunning the
schedule on the known final topology. No word headers go on the data lane."""
from amplitude import *
from numba import njit
@njit
def schedule(adj,side):
    # adj maps each surviving site to survivor index or (-1 - actual sink ID).
    size=len(adj)
    # A node receives at most 4 words per 2 ticks. 32 slots plus overflow check.
    queue=np.empty((size,64),np.int32)
    end=np.full(size,2,np.int32);first=np.zeros(size,np.int32)
    known=np.zeros((size,4),np.bool_)
    sent=np.zeros((size,4),np.int16)
    path=np.full((2*size,24),-1,np.int32)
    when=np.zeros((2*size,24),np.int16)
    depth=np.zeros(2*size,np.int32)
    final=np.full(2*size,-1,np.int32)
    ready=np.zeros(2*size,np.int32)
    trace=np.zeros(48,np.int32);maxqueue=2
    for i in range(size):
        queue[i,0]=2*i;queue[i,1]=2*i+1
        for j in range(4):known[i,j]=adj[i,j]<0  # descriptor already received
    for t in range(1,46):
        # On odd rounds A sends geometry, even B. Two of three spare bits
        # per port are distance-front and reservation for the next round.
        # Opposite directions carry data reserved on the previous round.
        start=0 if t%2 else side
        for i in range(start,start+side):
            if first[i]==end[i]:continue
            used=0
            for _ in range(4):
                if first[i]==end[i]:break
                if ready[queue[i,first[i]]]>t:break
                choice=-1
                for j in range(4):
                    if known[i,j] and not ((used>>j)&1):
                        if choice<0 or sent[i,j]<sent[i,choice]:choice=j
                if choice<0:break
                used|=1<<choice
                sent[i,choice]+=1
                id=queue[i,first[i]];first[i]+=1
                path[id,depth[id]]=i;when[id,depth[id]]=t+1;depth[id]+=1
                j=adj[i,choice]
                trace[t+1]+=1
                if j<0:final[id]=-1-j
                else:
                    ready[id]=t+3
                    assert end[j]<64
                    queue[j,end[j]]=id;end[j]+=1
                    maxqueue=max(maxqueue,end[j]-first[j])
        # Mark these arrivals unavailable to the opposite side at t+1.
        # Its next chance to reserve this word is t+3 (after reception).
        # Use a release time per word, enforced above.
        for i in range(side-start,2*side-start):
            if known[i].any():continue
            for j in range(4):
                k=adj[i,j]
                if k>=0 and known[k].any():known[i,j]=True
        if np.min(final)>=0:break
    assert np.min(final)>=0
    return final,trace,depth,maxqueue,path,when
def ports(g):
    active=np.r_[g.anchor,g.anchor+g.N]
    x=np.arange(len(g.adj),dtype=np.int32)
    ids=-1-x
    ids[active]=np.arange(len(active))
    return ids[g.adj[active]],active
def audit_routes(g):
    adj,active=ports(g)
    target,trace,depth,mx,path,when=schedule(adj,len(active)//2)
    assert (g.sub[target%g.N]!=0).all()
    slots=int(np.bincount(target).max())
    stats=dict(words=len(target),used=int(np.count_nonzero(np.bincount(target))),max_slots=slots,
        hops=int(depth.max()),stop=int(np.flatnonzero(trace)[-1]),buffer=mx,traffic=int(trace.sum()),trace=trace.tolist())
    return target,stats
def final_graph(n,m):
    op=Update(None);op(np.zeros_like(m),settings)
    return op(m,(0,0,0))
if __name__=='__main__':
    o=dest('lanes')
    for r in ['threshold','seed']:
        for seed in (1206,1207):
            m=list(fronts(45,seed,r))[-1]
            g=final_graph(45,m);target,d=audit_routes(g);del g;gc.collect()
            print(r,seed,d,flush=True)
            save(o/(r+str(seed)+'.json'),d)
