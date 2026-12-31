from scan import *
import rig
assert all(sha(here0/k)==v for k,v in json.loads((here0/'engine.json').read_bytes()).items())
engine=ct.CDLL(str(here0/'flip.dll'))
for name in ['init','destroy','counts','save_arrays','audit','features','backup']:
    f=getattr(engine,name);oldfn=getattr(api.lib,name)
    f.argtypes=oldfn.argtypes;f.restype=oldfn.restype
engine.constrained.argtypes=lib.constrained.argtypes;engine.constrained.restype=ct.c_int
engine.batch.argtypes=[P,ct.c_int,ct.c_int,ct.c_ulonglong,P];engine.batch.restype=ct.c_int
engine.force.argtypes=[P,ct.c_longlong,ct.c_longlong,ct.c_longlong];engine.force.restype=ct.c_int
def use():
    api.lib=engine;rig.lib=engine
def batch(x,ns,nt,seed):
    log=np.empty((ns+nt,5),np.int64)
    n=engine.batch(x.ptr,ns,nt,int(seed),log.ctypes.data)
    assert n>=0
    return log[:n].copy()
def force(x,a,b,c):
    assert engine.force(x.ptr,int(a),int(b),int(c))==1
def rep(data):
    h,v,p=data
    return set(map(tuple,v[p[:,1:6],0]))
def check_ratio(data,edge,poles):
    h,v,p=data
    times=dict(v.tolist())
    a,b=edge;c,d=poles
    E=v[p[:,1:6],0]
    S=E[np.any(E==a,axis=1)&np.any(E==b,axis=1)]
    assert len(S) and not np.any(np.any(E==c,axis=1)&np.any(E==d,axis=1))
    rings=[{tuple(q for q in row if q not in (a,b,c,d)) for row in S if w in row} for w in (c,d)]
    assert rings[0]==rings[1] and len(rings[0])*2==len(S)
    assert all(len(x)==2 for x in rings[0])
    # Number of source triples producing this specific replacement.
    if times[a]==times[b]:
        assert times[a]!=0
        count=sum(sum(times[w]==times[a] for w in row)==4 for row in S)
        return int(count)*2,24*len(p)
    return 2*len(S),60*len(p)
def validate():
    job=guard.limit()
    cpv=cp(4408)
    data,_=fresh(-2,62511)
    x=api.Geometry(data);r,q=step(x,50123,cpv,340);ref=x.pack();del x
    use()
    x=api.Geometry(data);r2,q2=step(x,50123,cpv,340)
    assert r==r2 and (q==q2).all() and all(np.array_equal(a,b) for a,b in zip(ref,x.pack()))
    del x
    stats=[]
    for i,d in enumerate((data,endpoint(1,15),endpoint(4,15))):
        guard.gate()
        x=api.Geometry(d);x.audit();pin=keys(d)[0]
        for j in range(2):
            before=x.pack()
            events=batch(x,4000 if j==0 else 0,4000 if j==1 else 0,535133+i*2+j)
            after=x.pack();x.audit()
            assert keys(after)[0]==pin
            assert np.array_equal(before[0][[0,1,3,4]],after[0][[0,1,3,4]])
            if len(events):
                y=api.Geometry(before)
                n=0
                for _,a,b,c,e in events:
                    fwd=check_ratio(y.pack(),(a,b),(c,e))
                    force(y,a,b,c)
                    back=check_ratio(y.pack(),(c,e),(a,b))
                    assert fwd==back and fwd[0]>0
                    n+=1
                    if n>=10:break
                y.audit()
                for _,a,b,c,e in events[:n][::-1]:force(y,c,e,a)
                assert rep(y.pack())==rep(before)
                for _,a,b,c,e in events[::-1]:force(x,c,e,a)
                assert rep(x.pack())==rep(before)
                x.audit();del y
            stats.append([i,j,len(events),min(len(events),10)])
            print(stats[-1],guard.mem(),flush=True)
        del x
    assert all(sum(r[2] for r in stats if r[1]==k)>0 for k in (0,1))
    put(here0/'verified.json',dict(exact=50123,cases=stats))
if __name__=='__main__':validate()
