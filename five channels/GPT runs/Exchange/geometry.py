"""Local H move library. Geometry arrays are in live bag order with opposite-face indices."""
import ctypes as c, numpy as np, json,hashlib,sys,os
from pathlib import Path
home=Path(__file__).resolve().parent
dll=home/'exchange2.dll'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if sha(dll)!=next(v for k,v in json.loads((home/'exchange2.dll.json').read_bytes()).items() if k.endswith('exchange2.dll')):
    raise ValueError('engine hash mismatch')
lib=c.CDLL(str(dll))
P,I,J=c.c_void_p,c.c_int,c.c_longlong
for fn,ret,args in [('init',P,[P,P,P]),('destroy',None,[P]),('counts',None,[P,P]),('save_arrays',I,[P,P,P]),('audit',I,[P,I]),('features',I,[P,P]),('backup',I,[P,I]),('step',I,[P,J,P,c.c_ulonglong,c.c_char_p,c.c_char_p,P])]:
    f=getattr(lib,fn);f.argtypes=args;f.restype=ret
def check(v):
    if not v:raise RuntimeError('H engine operation failed')
def arrays(p):
    s=json.loads(Path(p).read_bytes()); vv=s['vtime'];pp=s['pent'];nn=s['nbr']
    extra=s.get('extra') or {}
    if extra.get('lab') or extra.get('kind')=='t3_winding_markers_v1':raise ValueError('requires gate-off geometry without markers')
    ids=(extra.get('cdt4_engine') or {}).get('vert_bag_order',list(map(int,vv)))
    assert len(set(ids))==len(ids)==len(vv)
    vi={k:i for i,k in enumerate(ids)}
    pi={int(k):i for i,k in enumerate(pp)}
    v=np.asarray([(k,vv[str(k)]) for k in ids],np.int64)
    a=np.asarray([[int(k),*map(vi.__getitem__,row),*map(pi.__getitem__,nn[k])] for k,row in pp.items()],np.int64)
    return np.asarray([s['K'],s['next_vid'],s['next_pid'],len(v),len(a)],np.int64),v,a
class Geometry:
    ptr=None
    def __init__(self,data):
        h,v,p=[np.ascontiguousarray(a,dtype=np.int64) for a in data]
        if h.shape!=(5,) or v.shape!=(h[3],2) or p.shape!=(h[4],11):raise ValueError('invalid array sizes')
        self.ptr=lib.init(h.ctypes.data,v.ctypes.data,p.ctypes.data)
        check(self.ptr)
    def __del__(self):
        if self.ptr:lib.destroy(self.ptr)
    def audit(self,full=True):check(lib.audit(self.ptr,int(full)))
    def counts(self):
        h=np.empty(7,np.int64);lib.counts(self.ptr,h.ctypes.data)
        return h
    def pack(self):
        h=self.counts()[:5].copy()
        v=np.empty((h[3],2),np.int64);p=np.empty((h[4],11),np.int64)
        check(lib.save_arrays(self.ptr,v.ctypes.data,p.ctypes.data))
        return h,v,p
    def info(self):
        k,_,_,n0,n4,a,b=map(int,self.counts())
        z=np.zeros((3,k),np.int64)
        check(lib.features(self.ptr,z.ctypes.data))
        nv,O,V=z.tolist()
        if min(nv)<=0 or min(O)<=0 or sum(nv)!=n0 or sum(V)!=a or a+b!=n4:raise ValueError('inconsistent counts')
        return dict(nv=nv,O=O,V=V,N0=n0,N4=n4,N41=a,N32=b)
    def backup(self):check(lib.backup(self.ptr,0))
    def restore(self):check(lib.backup(self.ptr,1))
    def step(self,couplings,n,seed=0,rng=''):
        cp=np.ascontiguousarray(couplings,dtype=np.float64)
        if cp.shape!=(5,) or not np.isfinite(cp).all() or n<0:raise ValueError('invalid block')
        out=c.create_string_buffer(65);stats=np.zeros((7,3),np.int64)
        check(lib.step(self.ptr,n,cp.ctypes.data,seed,rng.encode(),out,stats.ctypes.data))
        assert stats.sum()==n
        return out.value.decode(),stats
