from pathlib import Path
import sys,json,ctypes as c,hashlib,os,psutil,time,math
here=Path(__file__).resolve().parent
e=here.parents[1]/'Boundary growth 2026-12-25/R5 200k/Exchange'
sys.path.insert(0,str(e))
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import numpy as np
import geometry as ref
from concurrent.futures import ThreadPoolExecutor
P=c.c_void_p;J=c.c_longlong;I=c.c_int
dll=here/os.environ.get('TRIAL_DLL','test1.dll')
def read(p):return json.loads(Path(p).read_bytes())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
for p,h in read(str(dll)+'.json').items():assert sha(p)==h
lib=c.CDLL(str(dll))
for name,r,args in [('init',P,[P]*3),('destroy',None,[P]),('audit',I,[P,I]),('counts',None,[P,P]),('features',I,[P,P]),('save_arrays',I,[P]*3),('bench',I,[P,J,J,J,P,c.c_ulonglong,c.c_char_p,c.c_char_p,P,I,I])]:
 fn=getattr(lib,name);fn.restype=r;fn.argtypes=args
class Geo:
 def __init__(self,data):
    self.x=lib.init(*[a.ctypes.data for a in data]);assert self.x
 def __del__(self):
    if self.x:lib.destroy(self.x)
 def audit(self):assert lib.audit(self.x,1)
 def pack(self):
    h=np.empty(7,'i8');lib.counts(self.x,h.ctypes.data)
    v=np.empty((h[3],2),'i8');p=np.empty((h[4],11),'i8')
    assert lib.save_arrays(self.x,v.ctypes.data,p.ctypes.data)
    return h[:5],v,p
 def go(self,cp,seed,rng,n,s,t,mode=1,back=False):
    out=c.create_string_buffer(65);a=np.zeros(40,'i8')
    assert lib.bench(self.x,n,s,t,cp.ctypes.data,seed,rng.encode(),out,a.ctypes.data,mode,back),a
    return out.value.decode(),a
def data_for(N,i):
 root=Path('C:/cdt_phase_test')
 if N==16000:
    run=root/'ordinary3_Fresh16k01';b=run/'measurement/block_00200000'
    cp=read(run/'complete.json')['cp']
 else:
    assert N==32000
    run=root/'ordinary3_Grown32k01'; b=run/'settle/block_00030000'
    k=next(x['used'] for x in map(json.loads,(run/'volume.jsonl').read_text().splitlines()) if x['phase']=='settle' and x['end']==30000)
    cp=[2.20205311516,.326138328034,k,.001,32000.]
 item=read(b/'verified.json')['items'][i]; f=b/item['file']
 assert sha(f)==item['sha256']
 with np.load(f,allow_pickle=False) as a:data=tuple(np.ascontiguousarray(a[k],dtype='i8') for k in 'hvp')
 return data,np.array(cp,dtype=float)
def canon(arr):
 h,v,p=arr
 # Round trips reuse the same vertex slot but rekey it. Restore initial vertex numbering by key except for replacements.
 return np.sort(p[:,1:6],axis=1)
def test(N,i):
 data,cp=data_for(N,i);original=ref.Geometry(data);original.audit()
 g=Geo(data);g.audit()
 n=int(N*1.76);seed=346557+N+i;r='';a=np.zeros(40,'i8')
 for k in range(10):
    rr,st=original.step(cp,n,seed,r)
    r,s=g.go(cp,seed,r,n,0,0,2);a+=s
    assert r==rr and (st.ravel()==s[:21]).all() and all(np.array_equal(u,v) for u,v in zip(original.pack(),g.pack())),k
 g.audit()
 result=dict(N=N,web=i+1,exact=n*10,stats=a.tolist())
 # A forced reversal for each full transfer. 8-2 undos assign different IDs, so compare simplices via persistent positions.
 for which in [0,1]:
    g=Geo(data);before=g.pack()
    r,s=g.go(cp,seed,'',0,0 if which else n,n*2 if which else 0,2,True)
    g.audit()
    after=g.pack()
    assert np.array_equal(before[0][3:],after[0][3:])
    # Rebuild the true slot numbers using unique temporal signatures of the removed cone or its untouched neighbours.
    def top(d):
        _,v,p=d
        # Valence-eight vertices in spatial paired reversals have only fixed neighbours and never share an edge.
        counts=np.bincount(p[:,1:6].ravel())
        labels=np.where(counts==8,-v[:,1]-1,v[:,0]) if not which else v[:,0]
        return sorted(map(tuple,np.sort(labels[p[:,1:6]],axis=1)))
    assert top(before)==top(after)
    assert s[25+5*which]>0
    result[['vertex','edge'][which]]=s[21:31].tolist()
 g=Geo(data)
 r,s=g.go(cp,seed,'',n,n,2*n,2)
 g.audit()
 loaded=ref.Geometry(g.pack());loaded.audit()
 assert s[25]>0 and s[30]>0
 result['mixed']=s.tolist();return result
def validate():
 with ThreadPoolExecutor(2) as pool:
    for d in pool.map(lambda ni:test(*ni),[(N,i) for N in [16000,32000] for i in [0,1]]):print(json.dumps(d),flush=True)
if __name__=='__main__':validate()

