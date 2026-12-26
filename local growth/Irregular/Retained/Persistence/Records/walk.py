from copy_rule import *
from spectrum import bands
@njit(parallel=True)
def project(z,adj,w,v,bins):
    # visible action of one exact rotation / route / inverse rotation step.
    y=np.empty_like(z)
    for i in prange(len(v)):
        for k in range(2):
            value=z[k,i];s=0.
            for j in range(4):
                u=adj[i,j]
                s+=w[i,j]*(z[k,u]-value)/(36.+9.*max(bins[i],bins[u]))
            y[k,i]=value+(2/3)*s/v[i]
    return y
def begin(g,z,prep,m,ridge=4.):
    base,mask,N=g.anchor,g.mask.ravel(),g.N
    del g.adj,g.w,g.vol,g.factor,g.parent,g.sub,g.pos
    gc.collect()
    b=prep(m,settings)
    owner=base[b.parent]+b.sub*mask[b.parent]
    return b,z[:,np.r_[owner,owner+N]]
def move8(g,z,prep,m,ridge=4.):
    b,y=begin(g,z,prep,m)
    bins=code(b.w,b.vol)
    for i in range(8):y=project(y,b.adj,b.w,b.vol,bins)
    return b,y
if __name__=='__main__':
    pulse.move=move8;pulse.steps[0]=92
    o=dest('eight')
    for r in ['threshold','seed']:
        run(o,45,r,1207,.055,tail=False,inspect=bands)
