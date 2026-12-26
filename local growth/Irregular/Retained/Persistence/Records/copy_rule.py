"""Isometric copy in volume coordinates. Same four corrections and external clock."""
from amplitude import *
def copy(g,z,prep,m,ridge=4.):
    base,mask,N=g.anchor,g.mask.ravel(),g.N
    del g.adj,g.w,g.vol,g.factor,g.parent,g.sub,g.pos
    gc.collect()
    b=prep(m,settings)
    owner=base[b.parent]+b.sub*mask[b.parent]
    y=z[:,np.r_[owner,owner+N]]
    assert np.allclose(np.bincount(owner,weights=b.vol[:b.N]),np.where(mask,1/27.,1.).repeat(1+26*mask.astype(int)))
    return b,correct(b,y,(2/3,)*4)
if __name__=='__main__':
    o=dest('copy')
    pulse.move=copy
    pulse.steps[0]=92
    for r in ['fixed','threshold','seed']:
        d=run(o,45,r,1207,.055,tail=False)
        val=d['rows'][-1]['readings'][-1]['H']
        if r=='fixed':ref=val
        print(r,'energy ratio',val/ref,flush=True)
