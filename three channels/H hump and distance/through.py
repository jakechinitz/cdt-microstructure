from scan import *
from owners import layer_data
import analyze
assert hashlib.sha256(Path('LEAVE_PLAN.md').read_bytes()).hexdigest()=='90973971986c45889e0b65634eee61211f4a828320218ca3649b58da350ad1ce'
dll=c.CDLL(str(here/'leave.dll'))
i,p=c.c_int,c.c_void_p
dll.many.argtypes=[i,i,p,i]+[p]*9+[i]
dll.one.argtypes=[i,i,p,i]+[p]*5+[i]
cap=1024
def work(n):
    return [np.empty(n,'i4'),np.empty(n,'i4'),np.zeros(n,'u8'),np.zeros(n,'u8'),np.zeros(n,'u8'),np.zeros(n,'u1')]
def hist64(g,targets,src,w,check):
    n,deg=g.shape;k=len(targets)
    assert all(z.flags.c_contiguous and z.dtype==np.int32 for z in (targets,src,g))
    assert src.shape==(64,) and min(src)>=0 and max(src)<k and len(set(src))==64
    assert len(set(targets))==k and min(targets)>=0 and max(targets)<n
    for x in w[2:]: x.fill(0)
    w[-1][targets]=1
    h=np.zeros((2,cap),'i4')
    args=(n,deg,g.ctypes.data,k,targets.ctypes.data,src.ctypes.data)
    d=dll.many(*args,*[x.ctypes.data for x in w],h.ctypes.data,cap)
    assert d>0 and np.all(h.sum(1)==32*(k-1)),d
    if check:
        y=np.zeros_like(h)
        assert dll.one(*args,w[0].ctypes.data,w[1].ctypes.data,y.ctypes.data,cap)==0
        assert np.array_equal(y,h)
    return h[:,:d+1].tolist()
def reorder(g):
    n=len(g);o=np.empty(n,'i4');ix=np.full(n,-1,'i4');z=np.empty_like(g)
    assert g.flags.c_contiguous and g.dtype==np.int32
    assert m.lib.order(n,g.ctypes.data,o.ctypes.data,ix.ctypes.data,z.ctypes.data)==n
    assert np.array_equal(ix[o],np.arange(n))
    return z,ix
def measure(g,owners,tt,layer,mass,O,seeder,control=False,spot=False):
    adj,ix=reorder(g)
    active=20*mass>=7*mass.max()
    assert len(owners)==mass.sum() and np.array_equal(np.bincount(layer),mass)
    w=work(len(adj))
    result={}
    for j in np.flatnonzero(active):
        m.gate()
        pick=layer==j;k=int(mass[j])
        src=seeder(int(j),k)
        local=near(tt[pick]);targets=ix[owners[pick]]
        assert ((local>=0)&(local<k)).all()
        a=hist64(local,np.arange(k,dtype='i4'),src,work(k),True)
        b=hist64(adj,targets,src,w,control or (spot and j==mass.argmax()))
        result[int(j)]=[a,b]
    return dict(mass=mass.tolist(),O=O.tolist(),h=result)
def small():
    f=m.root/'ordinary3_Opposite32k01/paths/block_00180000/1.npz'
    with np.load(f) as q:
        z=q['p'];g=z[:,6:11].astype('i4');v=z[:,1:6];t=q['v'][:,1]%40
    tm=t[v];bot=np.where(np.ptp(tm,1)>1,tm.max(1),tm.min(1))
    at=tm==bot[:,None];sel=at.sum(1)==4
    tt=np.sort(v[sel][at[sel]].reshape(-1,4),1)
    mass=np.bincount(bot[sel],minlength=40)
    O=np.zeros(40,'i8');np.maximum.at(O,t,np.bincount(v.ravel()))
    r=measure(g,np.flatnonzero(sel),tt,bot[sel],mass,O,lambda j,k: np.random.default_rng(100+j).choice(k,64,replace=False).astype('i4'),True)
    print('32k LowB exact check all active layers',len(r['h']),flush=True)
    with open('lowb_check.json','x') as f:json.dump(r,f)
def large(r,spot):
    name,t=r['name'],r['t']
    g,info=m.read_h(name,t)
    assert info['hash']==r['hash']
    owners,tt,layer,mass,O=layer_data(name,t,info)
    assert mass.tolist()==r['mass'] and O.tolist()==r['O']
    assert np.all(np.isin(layer,np.arange(80)))
    # Each spatial face leads across its shared base to a past-pointing owner.
    on=np.zeros(len(g),bool);on[owners]=True
    def seed(j,k):
        return np.random.default_rng(t+1000000*j+int(name[1])).choice(k,min(k,512),replace=False)[:64].astype('i4')
    return dict(info,**measure(g,owners,tt,layer,mass,O,seed,spot=spot),memory=m.mem())
if __name__=='__main__':
    assert __debug__
    job=m.limit();m.gate()
    if not Path('lowb_check.json').exists():small()
    for tag in ('primary','repeat'):
        rows=analyze.get(tag)
        for t in sorted(set(r['t'] for r in rows)):
            for name in ('H4','H3','H1','H2'):
                r=next(v for v in rows if (v['t'],v['name'])==(t,name))
                file=Path(f"paired_{name}_{t}.json")
                if file.exists():
                    assert json.load(open(file))['hash']==r['hash']
                    continue
                m.gate();start=time.perf_counter()
                item=large(r,t==400000)
                with file.open('x') as f:json.dump(item,f)
                print(tag,name,t,'seconds',round(time.perf_counter()-start,2),'MiB',m.mem(),flush=True)
