"""Also hold total N0 fixed in a further sensitivity check. Same subsets overlap extensively."""
from fourvolume import *
def indices3(v,k):
    n=len(v)
    idx=indices(n,min(k,n-k))
    totals=np.stack([col[idx].sum(axis=1) for col in v.T],1)
    if k>n//2:totals=v.sum(0)-totals
    base=np.array([260000,330000,40700]) if len(v)==20 and v[0,0]>200000 else (np.array([16000,20000,2400]) if len(v)==20 else np.array([32000,40000,5000]))
    a,b,c=(totals[:,:3]-base*k).astype(np.int64).T
    assert max(abs(c))<1000000 and max(abs(b))<1000000 and max(abs(a))<100000
    key=(a*2000001+b)*2000001+c
    return key,totals/k
def test(x,y,k):
    a,u=indices3(x,k);b,v=indices3(y,k)
    common=np.intersect1d(a,b)
    if not len(common):return
    means=[]
    for key,t in [(a,u),(b,v)]:
        mask=np.isin(key,common)
        j=np.searchsorted(common,key[mask])
        means.append(np.stack([np.bincount(j,weights=z)/np.bincount(j) for z in t[mask].T],1))
    d=means[1]-means[0]
    assert np.abs(d[:,:3]).max()<1e-6
    return dict(k=k,totals=len(common),values=d[:,3:].mean(0).tolist())
if __name__=='__main__':
    out={}
    for a,b in [('32_1','32_2'),('16_1','16_2'),('H1','H3'),('H2','H3'),('H1','H4'),('H2','H4'),('H1','H2')]:
        x,y=dataset(a),dataset(b)
        res=[]
        for k in ([3,2,1] if len(x)>20 else range(20,0,-1)):
            r=test(x,y,k)
            if r:res.append(r)
            if len(res)>=2:break
        out[a+'-'+b]=res
        print(a,b,[(r['k'],r['totals'],np.round(r['values'],4).tolist()) for r in res],flush=True)
    with open('allcounts.json','x') as f:json.dump(out,f,indent=2)
