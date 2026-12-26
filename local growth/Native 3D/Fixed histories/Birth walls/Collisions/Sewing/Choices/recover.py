"""Detect anchor multiplicities from the pile heights in the base chart."""
from births import *
def recover(w):
    n=w.n
    heights=defaultdict(lambda:[0]*4)
    for x,r in w.pts:
        if x[3]<w.T:
            for i in I:heights[x][i]=max(heights[x][i],r[i])
    out=Counter()
    for x in sorted(heights,key=lambda x:x[3]):
        j=x[3];d=0
        for i in I:
            diff=0
            for mask in product(*[((0,) if k==i else (0,1)) for k in I]):
                y=tuple((x[k]-mask[k])%n for k in range(3))+(j-sum(mask),)
                diff+=(-1)**sum(mask)*heights[y][i]
            if i==0:d=diff
            assert d==diff
        b=d+2*out[x[:3]+(j-n,)]-out[x[:3]+(j-2*n,)]
        assert b>=0
        if b:out[x]=b
    return out
if __name__=='__main__':
    data=[]
    for name,B in [('separate',[(3,0,0,8),(0,3,0,8),(0,0,3,8)]),('double',[o,o]),('triple',[o]*3),('late',[o,(0,0,0,12)]),('mix',[o,o,(1,3,0,8),(2,2,0,9)])]:
        w=History(4,31,B);a=recover(w)
        assert a==Counter(B)
        result=dict(case=name,extracted=list(a.items()),**local(w))
        if name=='separate':
            x=(0,0,0,9)
            deg=Counter(w.arrows.values())
            row=[w.ids[x,(0,0,0,k)] for k in range(4)]
            result.update(incoming=[deg[y] for y in row],ticks=[w.ticks()[y] for y in row])
            assert deg[row[2]]==deg[row[3]]==1 and w.arrows[row[2],3]==row[3]
            z=check(w,4,26);result.update(geometry=z)
            assert z['chart_min']>0 and not any(z[k] for k in ['folds','boundary_inside','holes','wrong','missing','overfull'])
        data.append(result);print(name,a,result['relays'],flush=True)
        del w;gc.collect()
    with (here/datetime.now().strftime('recover_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(data,f,indent=2)
