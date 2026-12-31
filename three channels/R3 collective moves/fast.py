"""Standalone gate-off ordinary r=3 geometry class. No auto-install and no production writes."""
import os,sys,hashlib,json,ctypes as c
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
e=here.parents[1]/'Boundary growth 2026-12-25/R5 200k/Exchange'
sys.path.insert(0,str(e))
import geometry as ref
dll=here/'test2.dll'
def read(p):return json.loads(Path(p).read_bytes())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
for p,h in read(str(dll)+'.json').items():
 if sha(p)!=h:raise RuntimeError(p)
lib=c.CDLL(str(dll))
P=c.c_void_p;J=c.c_longlong;I=c.c_int
for name,r,args in [('init',P,[P]*3),('destroy',None,[P]),('audit',I,[P,I]),('counts',None,[P,P]),('features',I,[P,P]),('save_arrays',I,[P]*3),('bench',I,[P,J,J,J,P,c.c_ulonglong,c.c_char_p,c.c_char_p,P,I,I])]:
 fn=getattr(lib,name);fn.restype=r;fn.argtypes=args
check=ref.check
class Fast:
    ptr=None
    def __init__(self,data):
        h,v,p=[np.ascontiguousarray(a,dtype=np.int64) for a in data]
        check(h.shape==(5,) and h[0]>=5 and v.shape==(h[3],2) and p.shape==(h[4],11))
        self.ptr=lib.init(h.ctypes.data,v.ctypes.data,p.ctypes.data)
        check(self.ptr);self.audit()
    def __del__(self):
        if self.ptr:lib.destroy(self.ptr)
    def audit(self,full=True):check(lib.audit(self.ptr,int(full)))
    def counts(self):
        h=np.empty(7,'i8');lib.counts(self.ptr,h.ctypes.data);return h
    def pack(self):
        h=self.counts()[:5].copy();v=np.empty((h[3],2),'i8');p=np.empty((h[4],11),'i8')
        check(lib.save_arrays(self.ptr,v.ctypes.data,p.ctypes.data))
        return h,v,p
    def info(self):
        k,_,_,n0,n4,a,b=map(int,self.counts())
        z=np.zeros((3,k),'i8')
        check(lib.features(self.ptr,z.ctypes.data))
        nv,O,V=z.tolist()
        check(min(nv)>0 and min(O)>0 and sum(nv)==n0 and sum(V)==a and a+b==n4)
        return dict(nv=nv,O=O,V=V,N0=n0,N4=n4,N41=a,N32=b)
    def step(self,couplings,n,seed=0,rng=''):
        cp=np.ascontiguousarray(couplings,dtype=np.float64)
        check(cp.shape==(5,) and np.isfinite(cp).all() and n>=0 and cp[0]==2.20205311516 and cp[1]==.326138328034 and cp[3]==.001)
        out=c.create_string_buffer(65);stats=np.zeros(40,'i8')
        check(lib.bench(self.ptr,n,0,0,cp.ctypes.data,seed,rng.encode(),out,stats.ctypes.data,1,0))
        check(stats[:21].sum()==n and not stats[21:31].any())
        return out.value.decode(),stats[:21].reshape(7,3)
