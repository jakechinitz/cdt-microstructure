"""Actual intrinsic three-volume of a cut, using real-time simplex coordinates."""
from suite import *
from fractions import Fraction as Q
@lru_cache(None)
def profile(h,m):
    *_,v,g,_tri=shape(h,m)
    base=shape((0,1,2,3,4),m)[3]
    z=[]
    for j in range(h[-1]):
        x=Q(2*j+1,2)
        d=sum(4*max(Q(0),x-a)**3/prod(b-a for b in h if b!=a) for a in h)
        z.append(v*sqrt(g)*float(d)/(24*base))
    return z
def slices(w):
    t=w.ticks()
    cnt=Counter(t.values())
    G=Counter((t[v[0]],tuple(t[a]-t[v[0]] for a in v)) for v,p in w.P)
    indeg=Counter(w.arrows.values())
    incoming=Counter(indeg[a] for a in t if 4<=t[a]<=w.T-5)
    rows=[]
    for m in (4,3):
        totals=Counter()
        for (s,h),n in G.items():
            for j,value in enumerate(profile(h,m)):totals[s+j]+=n*value
        data=[totals[j] for j in range(4,w.T-4)]
        assert abs(data[0]-w.n**3)<1e-7 and abs(data[-1]-cnt[w.T-5])<1e-7
        rows.append(dict(memory=m,start_cut=4.5,counts=[cnt[j] for j in range(4,w.T-4)],vol=data,peak=max(data),peak_cut=4.5+data.index(max(data)),incoming=dict(incoming)))
    return rows
if __name__=='__main__':
    file=folder/('slices_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.jsonl')
    with file.open('x') as out:
        for name,n,T,spots in cases:
            if name=='later':T+=9
            z=slices(History(n,T,spots))
            print(json.dumps(dict(name=name,series=z)),file=out,flush=True)
            print(name,[(round(r['peak'],3),round(r['vol'][-1],3)) for r in z],z[0]['incoming'],flush=True)
