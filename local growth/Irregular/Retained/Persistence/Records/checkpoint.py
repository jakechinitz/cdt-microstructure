"""A deterministic fixed-history replay experiment. Bits in flight use
idle reverse lanes during the last set of coordinate sweeps. Endpoint
record is kept on sites added since the initial slice."""
from lanes import *
from four import four
import hashlib
def slots(g):
    adj,active=ports(g)
    target,trace,depth,mx,path,when=schedule(adj,len(active)//2)
    assert np.all(g.sub[target%g.N]!=0)
    stop=np.flatnonzero(trace)[-1]
    assert stop<=32
    assert np.array_equal(path[:,0],np.arange(len(path))//2)
    used=[]
    for d in range(depth.max()):
        idx=np.flatnonzero(depth>d)
        src=path[idx,d]
        nextv=np.where(depth[idx]>d+1,path[idx,d+1],-1-target[idx])
        t=when[idx,d]
        # only legal links and only the idle direction in each round
        found=adj[src]==nextv[:,None]
        assert np.all(found.sum(1)==1)
        assert np.array_equal(t%2,src>=len(active)//2)
        if d:assert np.all(t>=when[idx,d-1]+3)
        used.append((src.astype(np.int64)*4+found.argmax(1))*64+t)
    used=np.concatenate(used)
    assert len(used)==len(np.unique(used))==trace.sum()
    # Destination order on each site is arrival round then sender ID.
    idx=np.arange(len(target));source=path[idx,depth-1]
    perm=np.lexsort((source,when[idx,depth-1],target))
    result=dict(finish=int(stop),reserved=32,hops=int(depth.max()),peak_slots=int(np.bincount(target).max()),stored_sites=len(np.unique(target)),words=len(perm),temporary_queue=int(mx),word_hops=len(used))
    return perm,result
def evaluate(first,rule,seed,n):
    masks=list(fronts(n,seed,rule));op=Update(coeff());g=op(np.zeros_like(masks[0]),settings)
    z=initial(g,.055) if first is None else first.copy()
    # Independent integrator buffer and the saved input temporarily at roots.
    saved=z.T.copy().view(np.uint64).ravel()
    for i in range(5):
        if i:g,z=four(g,z,op,masks[i-1])
        if i==4:
            perm,d=slots(g)
            log=saved[perm];del saved
        readings=propagate(g,z,i)
    return log,z,d,readings[-1]
def go(n,seed,rule,do_inverse):
    pulse.steps[0]=88
    log,y,d,last=evaluate(None,rule,seed,n)
    # Rebuild the descriptor from the masks alone and replay the routing permutation in reverse.
    g=final_graph(n,list(fronts(n,seed,rule))[-1])
    perm,stats=slots(g)
    assert d==stats
    del g
    x=np.empty_like(log);x[perm]=log
    recovered=x.view(np.float64).reshape(-1,2).T.copy()
    start=Update(coeff())(np.zeros((n,)*3,bool),settings)
    expected=initial(start,.055)
    assert np.array_equal(recovered.view(np.uint64),expected.view(np.uint64))
    d.update(n=n,rule=rule,seed=seed,forward_rounds=1049,input_bytes=log.nbytes,bit_error=0,final=last,replay=do_inverse,checksum=hashlib.sha256(y.tobytes()).hexdigest())
    if do_inverse:
        # Recompute visible channels and clear the endpoint by bitwise XOR
        saved,y2,_,_=evaluate(recovered,rule,seed,n)
        assert np.array_equal(log,saved)
        y.view(np.uint64)[:]^=y2.view(np.uint64)
        assert not y.view(np.uint64).any()
        log^=x[perm]
        assert not log.any()
        d['cleared']=True
    print(n,rule,seed,d['finish'],d['bit_error'],last['H'],do_inverse,flush=True)
    return d
if __name__=='__main__':
    o=dest('replay')
    for n in map(int,sys.argv[1:]):
        pulse.steps[0]=88
        run(o,n,'fixed',1207,.055,tail=False,name='fixed'+str(n))
        for r in ['seed','threshold']:
            save(o/(r+str(n)+'.json'),go(n,1207,r,n==15 or r=='seed'))
