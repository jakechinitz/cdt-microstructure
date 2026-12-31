"""Retrospective. Trace H4's fixed 58–65 arc backwards through the C21 input. No new run."""
from point_union import old
from modes2 import spectral
from spatial import bfs
from contrast import *
_,I,k,sg=region('H4')
arc=I[k:k+8]; assert arc==list(range(58,66))
par=sg*(-1.)**np.arange(k,k+8)
def contrast(y):
    return 100*np.expm1(np.log(y)@par/4)
def measure(name,t):
    f=root/'large_volume_2026-12-08/runs'/name
    rec=next(x for x in map(json.loads,open(f/'op2_log.jsonl')) if x['sweep']==t)
    a,v,_=old(f/'snapshots'/('state_%d.json.gz'%t),rec)
    times=a[:,1][v];q=times[:,0]
    tip=(times==(q[:,None]-1)%80).sum(1)==4
    ok=tip|(((times==q[:,None]).sum(1)==4)&((times==(q[:,None]+1)%80).sum(1)==1))
    layer=(q[ok]-tip[ok])%80
    assert len(layer)*2==rec['N41'] and v.max()<65536
    tetra=np.sort(v[ok][times[ok]==layer[:,None]].reshape(-1,4),axis=1)
    out=[]
    for i in arc:
        tt=tetra[layer==i].astype('i8');n=len(tt)
        key=np.stack([((tt[:,u]*65536+tt[:,b])*65536+tt[:,c]) for u,b,c in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]],axis=1).ravel()
        ix=np.argsort(key).reshape(-1,2);assert np.all(key[ix[:,0]]==key[ix[:,1]]) and np.all(np.diff(key[ix[:,0]])>0)
        near=np.empty(len(key),'i4');near[ix]=ix[:,::-1]//4
        g=near.reshape(-1,4)
        orig=np.random.default_rng(t-800000+1000000*i+names.index('H4')).choice(n,min(128,n),replace=False)
        out.append([n,bfs(g,orig)[3]/n**(1/3),*spectral(g)])
    c=[float(contrast(x))for x in np.array(out).T]
    return dict(name=name,t=t-800000,N41=rec['N41'],contrast=c,values=out)
if __name__=='__main__':
    with open('h4_origin.jsonl','x') as fp:
        for name,ts in [('C21',[510,600,700,800]),('H4',[810,900,1000,1100,1200,1390])]:
            for t in ts:
                z=measure(name,t*1000)
                print(json.dumps(z),file=fp,flush=True)
                print(name,z['t'],np.round(z['contrast'],2),flush=True)
