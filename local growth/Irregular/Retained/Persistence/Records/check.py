"""Replay traffic one word per port, then read the time-reversed trace."""
from checkpoint import *
def check(n,rule,seed):
    g=final_graph(n,list(fronts(n,seed,rule))[-1])
    adj,nodes=ports(g);target,trace,depth,mx,paths,times=schedule(adj,n**3)
    perm,summary=slots(g)
    # Work only with coordinates referred to by the trace.
    rng=np.random.default_rng(597)
    original=rng.bit_generator.random_raw(len(target));words=original.copy()
    loc=np.repeat(nodes,2)
    for direction in [1,-1]:
        if direction==-1:
            saved=words[perm]
            words.fill(0);words[perm]=saved
            assert np.all(loc==target) and np.all(g.sub[loc%g.N]!=0)
        for step in range(depth.max()) if direction==1 else reversed(range(depth.max())):
            I=np.flatnonzero(depth>step)
            src=nodes[paths[I,step]]
            dst=np.where(depth[I]==step+1,target[I],nodes[paths[I,step+1]])
            if direction<0:src,dst=dst,src
            assert np.all(loc[I]==src)
            assert np.all(np.any(g.adj[src]==dst[:,None],axis=1))
            loc[I]=dst
        if direction==-1:
            assert np.array_equal(words,original) and np.array_equal(loc,np.repeat(nodes,2))
    # Independent check with receiver dictionaries indexed only by arrival
    # time and port-neighbour. Inputs at t use availability at end of t-1.
    groups=[]
    for hop in range(depth.max()):
        I=np.flatnonzero(depth>hop)
        src=nodes[paths[I,hop]]
        dst=np.where(depth[I]==hop+1,target[I],nodes[paths[I,hop+1]])
        groups.append(np.column_stack([times[I,hop],src,dst,I]))
    events=np.vstack(groups)
    for sense in (1,-1):
        loc=np.repeat(nodes,2) if sense>0 else target.copy()
        for t in range(1,33) if sense>0 else range(32,0,-1):
            batch=events[events[:,0]==t]
            if len(batch)==0:continue
            s,d,i=batch[:,1:].T
            if sense<0:s,d=d,s
            assert len(np.unique(i))==len(i) and np.all(loc[i]==s)
            assert np.all(np.bincount(s)<=4)
            loc[i]=d
        assert np.array_equal(loc,target if sense==1 else np.repeat(nodes,2))
    summary['random_word_mismatches']=int(np.sum(words!=original))
    return summary
if __name__=='__main__':
    o=dest('verifylanes')
    for rule in ['seed','threshold']:
        d=check(45,rule,1207);print(rule,d,flush=True);save(o/(rule+'.json'),d)
