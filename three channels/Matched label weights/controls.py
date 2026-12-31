"""Descriptive checks, separate from the registered stuttering score."""
from summary import *
def allfour():
    names=['H1','H2','H3','H4']
    d=[load(n) for n in names]
    common=sorted(set.intersection(*[set(r['N'] for r in a) for a in d]))
    for n in common:
        vals=np.array([np.mean([r['W'] for r in a if r['N']==n],0) for a in d])
        delta=vals-vals[:2].mean(0)
        print('all4 N41',2*n,'frame counts',[sum(r['N']==n for r in a) for a in d],'relative to H1/H2 average',np.round(delta[:,5],4),'hard',np.round(delta[:,11],4))
def matched_peak(name):
    rows=load(name)
    # Fixed tetra count comparisons within a lineage. Pair adjacent observations by time in a stratum.
    # Score the larger peak minus the smaller. Exclude equal peak pairs.
    out=[]
    for nv in [False,True]:
        groups=defaultdict(list)
        for r in rows:
            for k in np.flatnonzero(r['mask']):
                key=(r['n'][k],r['u'][k] if nv else 0)
                groups[key].append((r['p'][k],r['w'][k]))
        pairs=[]
        for group in groups.values():
            for (p,w),(q,v) in zip(group[::2],group[1::2]):
                if p==q:continue
                pairs.append(np.r_[abs(np.log(p/q)),(w-v)[[5,11,17]]*np.sign(p-q)])
        if pairs:
            z=np.stack(pairs)
            out.append((len(z),z.mean(0).round(4).tolist(),round(z[:,1].std(),4)))
    print(name,out)
def claude(name):
    r=load(name)
    src=list(map(json.loads,open('fast'+name+'.jsonl')))
    # All simple cycles through seven dual links (not restricted to edge stars).
    c=np.array([np.array(q['counts']).sum(0)[[0,1,2,4,9]] for q in src])
    proxy=-c@np.array([.02166,-.00331,.00052,-.000081,.000013])
    y=np.array([v['W'][5] for v in r]);n=np.array([v['N'] for v in r])
    g=np.array([np.log(v['p'][v['mask']]).mean() for v in r])
    # Covariance after partialling out the linear volume direction in each group.
    def cov(a,b,nn):
        X=np.stack([np.ones(len(nn)),nn-nn.mean()],1)
        z=np.stack([a,b],1)
        return np.cov((z-X@np.linalg.lstsq(X,z,rcond=None)[0]).T)[0,1]
    print(name,'corr',round(np.corrcoef(proxy,y)[0,1],3),'cov short/full',round(cov(g,proxy,n),4),round(cov(g,y,n),4),
        'full halves',[round(cov(g[t],y[t],n[t]),4) for t in np.array_split(np.arange(len(g)),2)])
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:allfour()
    for name in sys.argv[1:] or ('16_1','16_2','32_1','32_2','H1','H2','H3','H4'):
        matched_peak(name);claude(name)
