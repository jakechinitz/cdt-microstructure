from template import *
def labels(g):
    n=g['n']
    x=np.array([v[0] for v in g['pts']])
    t=x[:,-1]-8
    d=np.column_stack([x[:,:3],(t-x[:,:3].sum(axis=1))%n])
    r=np.array([v[1] for v in g['pts']]);p=(t-d.sum(axis=1))//n
    assert np.array_equal(g['tt']-x[:,-1], np.where(p>=0,(d>0).sum(axis=1)+p,0)+r.sum(axis=1))
    a,b=g['edges'].T
    dx=(d[b]-d[a])%n
    assert dx.max()<=1
    return d,p,r,dx,a,b
def candidate(g):
    d,p,r,dx,a,b=labels(g)
    # A step from residue zero crosses the stack in that family in the new chart.
    # First contact aligns the old and new residue charts at the birth anchor.
    y=dx+r[b]-r[a]+np.where((p[a]>=0)[:,None],(d[a]==0)*dx, (d[b]>0)*(p[b]>=0)[:,None])
    return y,(p[a]<0)&(p[b]==0)
def experiment(g):
    y,mask=candidate(g);sp=(4*(y*y).sum(axis=1)-y.sum(axis=1)**2)/3
    base=resolve(g)[0];free=g['unit']<0
    res=Counter()
    z=label(g,base)
    for k in np.flatnonzero(mask&free):res[(float(z[k]),int(g['T'][k]),round(float(9*sp[k]+g['T'][k]**2),4))]+=1
    print('unit changed',sum((~free)&(abs(sp-base)>1.e-7)),sum(mask&~free&(abs(sp-base)>1.e-7)))
    print('lengths',res.most_common(24))
    for name,s in [('all',sp),('front',np.where(free&mask,sp,base)),('fixed',np.where(free,sp,base))]:
        e,b=check(g,s)
        print(name,e,b)
        if not b.any():print(score(g,s)['raw'])
    return res
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):experiment(gather(n))
