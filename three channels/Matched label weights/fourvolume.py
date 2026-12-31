"""Follow-up after inspecting N41-only comparisons. Exact aggregate (N41,N32); no selection on label score."""
from summary import *
import itertools as it
root=Path('C:/cdt_phase_test')
def dataset(name):
    rows=load(name)
    if name.startswith('H'):
        src=root/'large_volume_2026-12-08/runs'/name
        start=int((src/'start_sweep.txt').read_text())
        meta={x['sweep']-start:x for x in map(json.loads,open(src/'op2_log.jsonl'))}
    else:
        src=root/('ordinary3_'+('Fresh16k01' if name.startswith('16') else 'Grown32k01'))/'measurement'
        meta={r['t']:json.loads((src/('block_%08d'%r['t'])/'verified.json').read_text())['items'][int(name[-1])-1]['state'] for r in rows}
    Y=[]
    for r in rows:
        m=meta[r['t']]
        assert m['N0']==r['U'] and m['N41']==2*r['N'] and m['N32']+m['N41']==m['N4']
        Y.append([m['N41'],m['N32'],m['N0'],*r['W'][[4,5,11,17]]])
    return np.array(Y)
def indices(n,k):
    if k==0:return np.empty((1,0),np.int16)
    return np.fromiter(it.chain.from_iterable(it.combinations(range(n),k)),np.int16).reshape(-1,k)
def sets(data,k):
    n=len(data);idx=indices(n,min(k,n-k))
    a=np.stack([col[idx].sum(axis=1) for col in data.T],1)
    if k>n//2:a=data.sum(0)-a
    # all volume sums fit below 1e8 per coordinate
    assert 0<=np.min(a[:,:2]) and np.max(a[:,:2])<100000000
    key=a[:,0].astype(np.int64)*100000000+a[:,1].astype(np.int64)
    u,inv,c=np.unique(key,return_inverse=True,return_counts=True)
    return u,np.stack([np.bincount(inv,weights=v)/c/k for v in a.T[2:]],axis=1),c
def compare4(a,b,k):
    l,x,i=sets(a,k);h,y,j=sets(b,k)
    shared,s,t=np.intersect1d(l,h,assume_unique=True,return_indices=True)
    if not len(shared):return
    diff=y[t]-x[s]
    return dict(k=k,totals=len(shared),uniform_by_totals=diff.mean(0).tolist(),weighted=np.average(diff,axis=0,weights=i[s]*j[t]).tolist(),bounds=[diff[:,2].min(),diff[:,2].max()])
if __name__=='__main__':
    out={}
    data={n:dataset(n) for n in ['H1','H2','H3','H4','16_1','16_2','32_1','32_2']}
    for n,v in data.items(): print(n,'N32 range',min(v[:,1]),max(v[:,1]))
    for a,b in [('32_1','32_2'),('16_1','16_2'),('H1','H3'),('H2','H3'),('H1','H4'),('H2','H4'),('H1','H2')]:
        out[a+'-'+b]=results=[]
        for k in (range(3,0,-1) if a=='32_1' else range(20,0,-1)):
            z=compare4(data[a],data[b],k)
            if z:results.append(z)
            if len(results)==2:break
        print(a,b,[(r['k'],r['totals'],np.round(r['uniform_by_totals'],3).tolist(),round(r['weighted'][2],3)) for r in results],flush=True)
    with open('fourvolume.json','x') as f:json.dump(out,f,indent=2)
