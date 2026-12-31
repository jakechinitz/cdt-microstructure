"""One snapshot at a time. No sampler or production writes."""
import sys,ctypes as c,gzip,json,hashlib,time
from pathlib import Path
here=Path(__file__).resolve().parent
spec=here.parent/'H spectral dimension'
sys.path.insert(0,str(spec))
import measure as m
if __name__=='__main__':job=m.limit()
import numpy as np
assert hashlib.sha256((here/'PLAN.md').read_bytes()).hexdigest()=='cf8a9adbfcf664ac6a035954a650cb8fc10aef7e8fc9160ff2d17457bcbd5653'
lib=c.CDLL(str(here/'spans.dll'))
lib.walks.argtypes=[c.c_int,c.c_int]+[c.c_void_p]*5
trans=bytes(i if 48<=i<=57 else 32 for i in range(256))
def nums(x,w):
    return np.fromstring(x.translate(trans),sep=' ',dtype='i8').reshape(-1,w)
def layer_data(name,t,row):
    base=m.root/'large_volume_2026-12-08'/'runs'/name
    file=base/'snapshots'/('state_%d.json.gz'%row['sw'])
    ref=next(x for x in map(json.loads,open(base/'op2_log.jsonl')) if x['sweep']==row['sw'])
    assert ref['state_sha256']==row['hash']
    n=row['n'];v=np.empty((n,5),dtype='i4');h=hashlib.sha256()
    with gzip.open(file,'rb') as f:
        def read():
            z=f.read(1024*1024)
            h.update(z)
            return z
        z=read()
        while b'"pent"' not in z:
            more=read();assert more and len(z)<5*1024**2
            z+=more
        a=nums(z[z.index(b'{',z.index(b'"vtime"'))+1:z.index(b'}')],2)
        a=a[a[:,0].argsort()]
        assert len(a)==ref['N0'] and len(a)<65536 and (np.diff(a[:,0])>0).all()
        while b'{' not in z[z.index(b'"pent"'):]:z+=read()
        z=z[z.index(b'{',z.index(b'"pent"'))+1:]
        k=0
        while True:
            j=z.find(b'}')
            stop=j if j>=0 else z.rfind(b']')+1
            p=nums(z[:stop],6)[:,1:]
            ind=np.searchsorted(a[:,0],p)
            assert np.array_equal(a[ind,0],p)
            v[k:k+len(p)]=ind;k+=len(p)
            if j>=0:break
            more=read();assert more
            z=z[stop:]+more
        assert k==n
        while read():pass
    assert h.hexdigest()==row['hash']
    times=a[:,1].astype('i2')
    order=np.zeros(80,'i8')
    np.maximum.at(order,times,np.bincount(v.ravel(),minlength=len(a)))
    assert np.bincount(times).tolist()==ref['nv'] and order.tolist()==ref['O']
    tm=times[v]
    low,high=tm.min(axis=1),tm.max(axis=1)
    lower=np.where(high-low>1,high,low)
    bot=(tm==lower[:,None])
    assert (bot|(tm==((lower+1)%80)[:,None])).all()
    nbot=bot.sum(axis=1)
    assert np.all((nbot>0)&(nbot<5))
    take=nbot==4
    layer=lower[take]
    tt=np.sort(v[take][bot[take]].reshape(-1,4),axis=1)
    mass=np.bincount(layer,minlength=80)
    assert 2*len(tt)==ref['N41'] and (mass>0).all()
    assert np.array_equal(mass,np.bincount((lower[nbot==1]+1)%80,minlength=80))
    return lower,tt,layer,mass,order

def near(tt):
    x=tt.astype('i8')
    y=np.stack([((x[:,a]*65536+x[:,b])*65536+x[:,c]) for a,b,c in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]],axis=1).ravel()
    ix=y.argsort().reshape(-1,2)
    assert np.array_equal(y[ix[:,0]],y[ix[:,1]]) and (np.diff(y[ix[:,0]])>0).all()
    g=np.empty(len(y),'i4');g[ix]=ix[:,::-1]//4
    g=g.reshape(-1,4)
    assert np.all(np.diff(np.sort(g,axis=1),axis=1)>0)
    return g

def hist(g,seed):
    n=len(g);ns=min(n,512)
    src=np.random.default_rng(seed).choice(n,ns,replace=False).astype('i4')
    q=np.empty(n,'i4');d=np.empty_like(q);out=np.zeros((2,n),'i8')
    assert g.flags.c_contiguous and g.dtype==q.dtype
    assert lib.walks(n,ns,g.ctypes.data,src.ctypes.data,q.ctypes.data,d.ctypes.data,out.ctypes.data)==0
    assert out.sum()==ns*(n-1) and out[:,1].sum()==ns*4
    return out[:,:np.where(out.sum(axis=0)>0)[0][-1]+1].tolist()

def signed(mask,y):
    z=np.log(y.astype(float))
    return float(np.mean(((-1.)**np.arange(80)*(z-.5*(np.roll(z,1)+np.roll(z,-1))))[mask]))

def masked(g,mask,seed,direct=False):
    n=len(g);order=np.empty(n,'i4');ix=np.full(n,-1,'i4');adj=np.empty_like(g)
    assert g.flags.c_contiguous and m.lib.order(n,g.ctypes.data,order.ctypes.data,ix.ctypes.data,adj.ctypes.data)==n
    x=np.random.default_rng(seed).choice([-1.,1.],size=(n,4))
    x[~mask,:]=0
    x=x[order]
    count=int(mask.sum())
    y=np.empty_like(x)
    stop=1200 if direct else m.M
    s=np.empty((stop+1,4));s[0]=count/n
    for j in range(0,stop,20):
        m.gate()
        m.lib.moments(n,adj.ctypes.data,x.ctypes.data,y.ctypes.data,j+1,min(stop,j+20),int(direct),s.ctypes.data)
    s*=n/count
    P=s[m.T] if direct else m.weights@(2*s-1)
    assert np.all(P>0) and np.all(np.diff(P,axis=0)<1e-10)
    return P

def test():
    # regular cross-polytope boundary has spatial dual Q4
    import itertools
    tt=np.array([[i*2+b for i,b in enumerate(bits)] for bits in itertools.product((0,1),repeat=4)])
    h=np.sum(hist(near(tt),3),axis=0)
    assert h.tolist()==[0,64,96,64,16]
    path=m.root/'ordinary3_Opposite32k01/paths/block_00180000/1.npz'
    with np.load(path) as z:
        p=z['p'];g=p[:,6:].astype('i4');tm=z['v'][:,1][p[:,1:6]]
    l=tm.min(1);u=tm.max(1);lay=np.where(u-l>1,u,l)
    mass=np.bincount(lay)
    mask=mass[lay]>=mass.max()*.35
    z=masked(g,mask,3);direct=masked(g,mask,3,True)
    delta=float(np.max(abs(m.dim(z.mean(1))-m.dim(direct.mean(1)))))
    assert delta<1e-6
    print('Q4 exact, masked LowB direct error',delta,flush=True)
def scan(row):
    name=row['name'];t=row['t']
    seed=row.get('seed',3)
    g,info=m.read_h(name,t)
    assert info['hash']==row['hash']
    lower,tt,layer,mass,O=layer_data(name,t,info)
    counts=np.bincount(lower,minlength=80)
    mask=20*counts[lower]>=7*counts.max()
    eq=int((20*counts[lower]==7*counts.max()).sum())
    P=masked(g,mask,seed)
    del g
    ref=np.array(row['P'])
    assert row['times']==list(2*m.T)
    active=20*mass>7*mass.max()
    hs={}
    for j in np.flatnonzero(active):
        m.gate()
        hs[str(j)]=hist(near(tt[layer==j]),int(t+1000000*j+int(name[1])))
    return dict(info,starts=int(mask.sum()),ties=eq,P=P.tolist(),allP=ref.tolist(),seed=seed,spatial=hs,
                O=O.tolist(),mass=mass.tolist(),slabs=counts.tolist(),mem=m.mem())
def main():
    test()
    with open(here/'reference.jsonl','x') as f:
        for name in ('H1','H2','H3','H4'):
            m.gate();g,r=m.read_h(name,10000);del g
            _,_,_,mass,O=layer_data(name,10000,r)
            w=signed(mass>.35*mass.max(),O)
            print(json.dumps(dict(r,contrast=w,sign=1 if w>=0 else -1)),file=f,flush=True)
    for file,tag in [('curves','primary'),('additional','repeat')]:
        with open(here/(tag+'.jsonl'),'x') as out:
            for row in map(json.loads,(spec/(file+'.jsonl')).read_text().splitlines()):
                tic=time.time();m.gate()
                result=scan(row)
                print(json.dumps(result),file=out,flush=True)
                print(tag,row['name'],row['t'],round(result['starts']/row['n'],3),'MB',m.mem(),'sec',round(time.time()-tic,2),flush=True)
if __name__=='__main__':main()
