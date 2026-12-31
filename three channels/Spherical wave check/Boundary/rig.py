from pathlib import Path
import sys,ctypes as ct
base=Path(__file__).resolve().parent
old=base.parents[2]/'Boundary growth 2026-12-25/R5 200k/Exchange'
sys.path[:0]=[str(base.parent),str(old)]
from fixed import *
import geometry as api
dll=base/'boundary.dll'
assert all(sha(Path(p))==digest for p,digest in json.loads((base/'build.json').read_bytes()).items())
lib=ct.CDLL(str(dll))
P=ct.c_void_p
lib.constrained.argtypes=[P,ct.c_int,ct.c_longlong,P,ct.c_ulonglong,ct.c_char_p,ct.c_char_p,P]
lib.constrained.restype=ct.c_int
def step(g,n,cp,seed,state='',pin=0):
    a=np.array(cp,dtype=np.float64)
    stats=np.zeros(22,'i8');o=ct.create_string_buffer(65)
    assert len(a)==5 and lib.constrained(g.ptr,pin,n,a.ctypes.data,seed,state.encode(),o,stats.ctypes.data)
    assert sum(stats[:21])==n
    return o.value.decode(),stats
def cp(target,k4=.927144725):
    return (2.20205311516,.326138328034,k4,.001,target)
def start(source,bulk=0,L=6,nx=4,ny=3,mode=1):
    amp=np.ones(L,int) if mode==0 else np.sign(np.cos((np.arange(L)+.15)*mode*2*np.pi/L)).astype(int)
    def code(level):return np.where(np.arange(nx)[:,None]<nx//2+level*amp,1,-1)
    g=np.repeat(code(bulk)[:,:,None],L,axis=2)
    g[:,:,0]=code(source)
    p,v=mesh(L,g,(nx,ny))
    v=np.sort(v,axis=1)
    N=neighbors(v,len(p))
    a=np.c_[np.arange(len(p)),p[:,3]]
    b=np.c_[np.arange(len(v)),v,N]
    return (np.array([L,len(p),len(v),len(p),len(v)]),a,b),p
def slices(data):
    h,a,b=data
    v=b[:,1:6];t=a[:,1];lo,n,ordered,_=index(v,t,int(h[0]))
    return [a[ordered[(n==4)&(lo==k),:4],0] for k in range(h[0])]
def keys(data):
    return [set(map(tuple,s)) for s in slices(data)]
def validate():
    job=guard.limit()
    result=[]
    for seed,sign in enumerate([0,-2,2],890):
        guard.gate()
        d,p=start(sign);init=keys(d)
        x=api.Geometry(d);y=api.Geometry(d);x.audit();y.audit()
        target=x.info()['N41'];c=cp(target)
        a=b='';acc=np.zeros(21,int)
        for n in (63,776,12000,45000):
            a,sa=x.step(c,n,seed,a)
            b,sb=step(y,n,c,seed,b,-1)
            assert a==b and np.array_equal(sa.ravel(),sb[:21]) and not sb[21]
            assert all(np.array_equal(j,k) for j,k in zip(x.pack(),y.pack()))
            acc+=sa.ravel()
        x.audit()
        z=api.Geometry(d);u='';tot=np.zeros(22,int)
        for n in [5000]*12:
            u,st=step(z,n,c,seed,u)
            tot+=st
            assert init[0]==keys(z.pack())[0]
        z.audit();after=keys(z.pack())
        frac=[len(t&k)/len(t) for t,k in zip(init,after)]
        assert frac[0]==1 and max(frac[1:])<1
        row=dict(source=sign,target=target,comparisons=4,attempts=int(acc.sum()),accepted=acc.reshape(-1,3)[:,2],veto=tot[-1],pinned_accepted=tot[:21].reshape(-1,3)[:,2],initial_left=frac,info=z.info())
        print(row,flush=True)
        result.append(row)
    put(base/'validation.json',result)
if __name__=='__main__':validate()
