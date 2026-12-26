"""Full numerical trajectory reversal. One FP64 payload holds an exactly
representable integer multiple of 2^-35. Deterministic rounded shears.
Assumes same graph decisions, geometry code, time samples and arithmetic."""
from archive import *
unit=2.**35
@njit
def push(z,adj,w,factor,c):
    for i in range(len(factor)):
        x=z[0,i];s=0.
        for j in range(4):s+=w[i,j]*(z[0,adj[i,j]]-x)
        z[1,i]+=np.rint(s*factor[i]*c*unit)/unit
        assert abs(z[1,i])*unit<2.**51
@njit
def drift(z,h):
    for i in range(z.shape[1]):
        z[0,i]+=np.rint(z[1,i]*h*unit)/unit
        assert abs(z[0,i])*unit<2.**51
def integrate(g,z,i,s):
    lo,hi=times[i:i+2];n=[92,190,194,199,17][i]
    h=(hi-lo)/n
    a=scale(np.linspace(lo,hi,n+1))
    mid=scale(np.linspace(lo+h/2,hi-h/2,n))
    for j in (range(n+1) if s==1 else range(n,-1,-1)):
        if s<0 and j<n:drift(z,-h/mid[j]**3)
        push(z,g.adj,g.w,g.factor,s*h*a[j]*(.5 if j in [0,n] else 1.))
        if s>0 and j<n:drift(z,h/mid[j]**3)
def rounding(z):
    assert abs(z).max()*unit<2.**51
    return np.rint(z*unit)/unit
def same(x,y):
    # canonicalize signed zeros on the fixed-point lattice
    return np.array_equal((x*unit).astype(np.int64),(y*unit).astype(np.int64))
def trajectory(rule,n=15,seed=1201):
    masks=[np.zeros((n,)*3,bool)]+list(fronts(n,seed,rule))
    op=Update(coeff());g=op(masks[0],settings)
    x=rounding(initial(g,.065))
    ref=x.copy() # only for final assertion
    logs=[];audit=[];cost=0
    for i in range(5):
        integrate(g,x,i,1)
        if i==4:break
        g,y=four(g,x,op,masks[i+1])
        addr,d=spread(g,masks[i+1],masks[i])
        record=np.empty(x.shape,np.int64)
        record[:,addr]=(x*unit).astype(np.int64)
        logs.append(record);audit.append(d)
        cost+=d['route']+d['collect']+d['deal']
        x=rounding(y)
    final=sample(g,x,1.05,0.)
    del op,y,addr
    # Invert using only the final state, the four record arrays and the seed.
    for i in range(4,0,-1):
        integrate(g,x,i,-1)
        addr,_=spread(g,masks[i],masks[i-1])
        record=logs.pop()
        prev=record[:,addr].astype(np.float64)/unit
        # Reconstruct geometry independently, including earlier offsets.
        op=Update(coeff())
        for m in masks[:i]:a=op(m,settings)
        # Four deletes fields of its input graph. Retain an identical view
        # of the old graph for running the next interval backwards.
        clone=SimpleNamespace(**vars(a))
        restored,computed=four(clone,prev,op,masks[i])
        assert same(x,rounding(computed))
        assert np.array_equal(restored.pos,g.pos)
        # The basis output is uncomputed by XOR. Move old records back.
        tail=(x*unit).astype(np.int64)^((rounding(computed)*unit).astype(np.int64))
        assert not tail.any()
        record[:,addr]^=(prev*unit).astype(np.int64)
        assert not record.any()
        g=a;x=prev
    integrate(g,x,0,-1)
    assert same(x,ref) and not logs
    return dict(seed=seed,n=n,rule=rule,intervals=5,exact=True,stored_bytes=sum(a['old'] for a in audit)*16,
        extra_rounds=cost,cleared=True,trajectory_final=final,details=audit)
if __name__=='__main__':
    o=dest('return')
    for r in ['threshold','seed']:
        d=trajectory(r);save(o/(r+'.json'),d);print(r,d['exact'],d['stored_bytes'],d['extra_rounds'],flush=True)
