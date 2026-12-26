from run import *
pairfile=sorted(here.glob('pairs*/pairs.json'))[-1]
out=here/datetime.now().strftime('summary_%Y%m%d_%H%M%S_%f.json')
a=json.loads(pairfile.read_text())
o=(0,0,0,8)
boundaries=[]
for item in a:
    d=item['d'];spots=[o] if d is None else [o,(*d[:3],8)]
    b=Block(4,spots,39)
    half=checkhalf(b,34)
    assert sum(half.values())==item['pieces']
    assert all(tuple(sorted(h))==h for h in half)
    # Check the exact order of the group fixing this unordered multiset.
    labels=[zero] if d is None else [zero,tuple(d)]
    aut=sum(1 for off in set(labels) for p in perms if sorted(tuple((v[p[i]]+off[i])%4 for i in I) for v in labels)==sorted(labels))
    assert aut==item['C']
    V=math.fsum(shape(h)[2]*c for h,c in half.items())
    assert abs(V-item['default']['V4'])<1e-7
    boundaries.append(dict(d=d,order=aut,cover_end=b.end,collar=34,pair_volume=2*V))
    print(d,b.end,aut,flush=True)
    del b;gc.collect()
weights={}
for k in ['default','short','lag5zero','plus']:
    z=[r['placements']*math.exp(r[k]['angular']) for r in a[1:]]
    weights[k]=dict(one=8000*math.exp(2*a[0][k]['angular']),both=(6/4)**3*sum(z)**2,distinct=(6/4)**3*sum(z[1:])**2,repeated_share=z[0]/sum(z))
with out.open('x') as f:json.dump(dict(boundaries=boundaries,weights=weights),f,indent=2)
