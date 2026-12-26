from witness import *
from exact import count_angular
def stats(a):
    n=a['n'];L=a['L'];name=a['label'];B=[o]
    if a['m']-n==2:
        lag=int(name[3]) if name.startswith('lag') else 0
        d=tuple(map(int,name[-4:]));assert sum(d)%4==lag%4
        B+=[(*d[:3],8+lag)]
    w=History(n,L+5,B)
    t=w.ticks()
    r=engine.check(w,4,L)
    assert r['folds']==r['boundary_inside']==0 and r['chart_min']>0
    assert abs(r['chart_total_error'])<1e-6
    z=aggregate(w,L)
    for j,q in enumerate(lengths):assert abs(evaluate(z,q)['angular']-a['rules'][j]['A'])<1e-9
    area,wedges=count_angular(z)
    # Project away exactly flat hinge stars. For each regular hinge type, the
    # ratios of wedge multiplicities to whole turns are fixed in the flat
    # exterior. Subtract one flat star for each counted triangle of this type.
    out=Counter()
    for k,c in area.items():out[str(('h',k))]+=c
    for (h,ix),c in wedges.items():out[str(('w',h,ix))]+=c
    return dict(label=name,observed=[t[w.ids[p,(0,0,0,0)]] for p in B],folds=r['folds'],min_det=r['chart_min'],out=out)
if __name__=='__main__':
    with (root/datetime.now().strftime('audits_%Y%m%d_%H%M%S.jsonl')).open('x') as f:
        for a in delayed(4):
            z=stats(a)
            print(json.dumps(z),file=f,flush=True)
            print(a['label'],z['observed'],flush=True)
            gc.collect()
