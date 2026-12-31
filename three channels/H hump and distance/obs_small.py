"""Reproduce Claude's 32k 96-origin sample with exact per-origin BFS."""
import observer as o
from observer import np,ptr,ints,lib,m
from observer_scores import y_at
job=m.limit()
rng=np.random.default_rng(2)
rows={}
for t in [200000,185000,170000,155000,140000]:
    for j,name in enumerate(['LowA','LowB','HighA','HighB']):
        m.gate()
        with np.load(m.root/'ordinary3_Opposite32k01'/'paths'/f'block_{t:08d}'/f'{j}.npz') as z:
            g=ints(z['p'][:,6:11]);v=ints(z['p'][:,1:6]);times=ints(z['v'][:,1]%40)
        n=len(g)
        slab,nb,rank,cnt,O,touch=o.init(v,times,40)
        s=ints(rng.choice(np.flatnonzero(cnt[slab]>=.8*cnt.max()),96,replace=False))
        b=np.empty((96,60),'i4')
        q=np.empty(n,'i4');p=np.empty_like(q)
        assert g.min()>=0 and g.max()<n
        assert lib.balls(n,ptr(g),96,ptr(s),59,ptr(p),ptr(q),ptr(b))==0
        assert b[:,-1].mean()>=.2*n
        rows.setdefault(name,[]).append([y_at(b,n,sc)[1].std() for sc in ['1%','10%']])
ref=np.array([[.386,.384],[.416,.427],[.376,.362],[.401,.394]])
a=np.array([np.mean(rows[k],0) for k in rows])
print('Recomputed',a,'LowB over others',a[1]/a[[0,2,3]].mean(0),'peak MiB',m.mem(),flush=True)
assert np.max(abs(ref-a))<.00051
