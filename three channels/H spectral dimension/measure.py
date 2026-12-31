"""Archived spectral dimension. One low-priority process, hard commit limit, bounded stream buffer."""
import os,sys,time,json,gzip,hashlib,math,ctypes as c
from pathlib import Path
for k in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[k]='1'
import psutil
me=psutil.Process()
me.nice(psutil.IDLE_PRIORITY_CLASS)
def limit():
    # Windows job extended limits, x64, process commit at offset 112.
    assert c.sizeof(c.c_void_p)==8
    K=c.WinDLL('kernel32',use_last_error=True)
    K.CreateJobObjectW.restype=c.c_void_p
    job=c.c_void_p(K.CreateJobObjectW(None,None))
    ext=c.create_string_buffer(144)
    c.c_uint.from_buffer(ext,16).value=0x100
    c.c_size_t.from_buffer(ext,112).value=320*1024**2
    if not (job and K.SetInformationJobObject(job,9,ext,144) and K.AssignProcessToJobObject(job,c.c_void_p(-1))):
        raise c.WinError(c.get_last_error())
    return job
if __name__=='__main__':job=limit()
import numpy as np
root=Path('C:/cdt_phase_test')
here=Path(__file__).resolve().parent
lib=c.CDLL(str(here/'walk.dll'))
P=c.c_void_p;I=c.c_int
lib.parse.argtypes=[c.c_char_p,I,I,I,I,I,P,P,P]
lib.order.argtypes=[I,P,P,P,P]
lib.moments.argtypes=[I,P,P,P,I,I,I,P];lib.moments.restype=None
T=np.unique(np.round(np.geomspace(4,1200,22)).astype(int))
M=212
def coeff(t,m):
    if m>t:return 0.
    return math.comb(2*t,t-m)/2**(2*t)*(2 if m else 1)
weights=np.asarray([[coeff(int(t),m) for m in range(M+1)] for t in T])
assert abs(weights.sum(axis=1)-1).max()<1e-14
def mem():
    return round(me.memory_info().peak_pagefile/2**20,1)
def gate():
    while psutil.virtual_memory().available < 640*2**20:
        print('Waiting for memory',flush=True);time.sleep(15)
    if (here/'STOP').exists():raise KeyboardInterrupt
def read_h(name,t):
    b=root/'large_volume_2026-12-08'/'runs'/name
    sw=int((b/'start_sweep.txt').read_text())+t
    r=next(q for q in map(json.loads,open(b/'op2_log.jsonl')) if q['sweep']==sw)
    n=r['N4']
    assert 350000<n<800000 and abs(r['N41']-260000)<11000
    f=b/'snapshots'/('state_%d.json.gz'%sw)
    sha=hashlib.sha256()
    g=np.full((n,5),-1,'i4');keys=np.empty(n,'u8')
    tab=np.zeros(1<<(2*n).bit_length(),'i4')
    with gzip.open(f,'rb') as stream:
        def chunk():
            x=stream.read(512*1024)
            sha.update(x)
            return x
        rest=b''
        for nbr,key in enumerate([b'"pent"',b'"nbr"']):
            while key not in rest or b'{' not in rest[rest.index(key):]:
                x=chunk();assert x
                rest=rest[-100:]+x
            rest=rest[rest.index(b'{',rest.index(key))+1:]
            k=0
            while True:
                stop=rest.find(b'}')
                end=stop if stop>=0 else rest.rfind(b']')+1
                assert end>=0
                k=lib.parse(rest[:end],end,k,nbr,n,len(tab)-1,tab.ctypes.data,keys.ctypes.data,g.ctypes.data)
                assert k>=0,(k,name,sw)
                if stop>=0:
                    rest=rest[end+1:];break
                x=chunk();assert x
                rest=rest[end:]+x
            assert k==n,(k,n)
        while chunk():pass
    assert sha.hexdigest()==r['state_sha256']
    return g,dict(name=name,t=t,sw=sw,hash=sha.hexdigest(),n=n,N41=r['N41'])
def measure(g,seed=3,direct=False):
    g=np.ascontiguousarray(g,dtype='i4')
    n=len(g)
    order=np.empty(n,'i4');ix=np.full(n,-1,'i4');adj=np.empty_like(g)
    assert g.shape==(n,5) and lib.order(n,g.ctypes.data,order.ctypes.data,ix.ctypes.data,adj.ctypes.data)==n
    # Same signs as direct code in original file order, permuted with the graph.
    x=np.random.default_rng(seed).choice([-1.,1.],size=(n,4))[order]
    floor=x.mean(0)**2
    y=np.empty_like(x)
    nstep=1200 if direct else M
    s=np.empty((nstep+1,4));s[0]=1
    for j in range(0,nstep,20):
        gate()
        lib.moments(n,adj.ctypes.data,x.ctypes.data,y.ctypes.data,j+1,min(nstep,j+20),int(direct),s.ctypes.data)
    prob=s[T] if direct else weights@(2*s-1)
    assert np.all(prob>0) and np.all(np.diff(prob,axis=0)<1e-12)
    return prob,floor
def dim(z): return -2*np.diff(np.log(z))/np.diff(np.log(2*T))
def check():
    f=root/'ordinary3_Opposite32k01/paths/block_00180000/1.npz'
    g=np.load(f)['p'][:,6:11].astype('i4')
    z,_=measure(g)
    b,_=measure(g,direct=True)
    # Independent small-matrix implementation using the original ordering.
    v=np.random.default_rng(3).choice([-1.,1.],size=(len(g),4))
    err=0
    for i in range(1,31):
        v=sum(v[g[:,k]] for k in range(5))*.2
        if i in T:err=max(err,float(abs((v*v).mean(0)-z[list(T).index(i)]).max()))
    assert err<1e-12
    diff=abs(dim(z.mean(1))-dim(b.mean(1))).max()
    assert diff<1e-6
    # K6 has eigenvalues 1, -1/5. Exact quadratic form for each sign vector.
    G=np.array([[i for i in range(6) if i!=j] for j in range(6)],'i4')
    u,floor=measure(G,seed=45)
    ex=floor[None,:]+(1-floor[None,:])*.2**(2*T[:,None])
    assert np.max(abs(ex-u))<1e-12
    print(dict(frame=str(f),diff=float(diff),direct_peak=float(dim(b.mean(1)).max()),numpy_err=err,K6=float(abs(ex-u).max()),memory=mem()),flush=True)
if __name__=='__main__':
    assert __debug__
    gate()
    check()
    if 'check' not in sys.argv:
        with open(here/'curves.jsonl','x') as out:
            for t in (400000,460000,520000,580000):
                for name in ('H1','H2','H3','H4'):
                    start=time.perf_counter();gate()
                    g,row=read_h(name,t)
                    z,floor=measure(g)
                    del g
                    row.update(times=(2*T).tolist(),P=z.tolist(),floor=floor.tolist(),mem=mem())
                    print(json.dumps(row),file=out,flush=True)
                    print(name,t,'n4',row['n'],'peak',round(dim(z.mean(1)).max(),4),'peak_commit_MiB',mem(),'sec',round(time.perf_counter()-start,2),flush=True)
