"""Do separated local splits have disjoint influence under the finite update?
Control with the same second split on its own. All positions in primitive units."""
from geometry import *
def compare():
    n=45
    p=(4,6,8);q=(26,28,30)
    blank=np.zeros((n,)*3,bool)
    first=blank.copy();first[p]=1
    second=blank.copy();second[q]=1
    opts=14,0,131072
    f=Update(coeff());g=Update(coeff())
    a=f(blank,opts);b=f(first,opts)
    g(blank,opts);other=g(second,opts)
    c=f(second|first,opts)
    # parent anchors and all children of the first split
    comp=lambda graph,where: np.vstack([graph.pos[graph.anchor[where]],graph.pos[graph.N+graph.anchor[where]]])
    ids=np.arange(n**3);ref=comp(a,ids)
    change1=comp(b,ids)-ref;change2=comp(other,ids)-ref
    both=comp(c,ids)-ref
    def norm(v):return np.max(np.abs(v.reshape(2,len(ids),3)),axis=(0,2))
    affected=norm(both-change1)>1e-12
    assert np.max(abs(both-change1-change2))<1e-12
    assert not np.any((norm(change1)>1e-12)&affected)
    i=np.ravel_multi_index(p,first.shape)
    for z in [0,1]:
        idx=b.anchor[i]+np.arange(27)
        assert np.allclose(b.pos[idx+z*b.N],c.pos[idx+z*c.N],rtol=0,atol=0)
        assert np.array_equal(b.w[idx+z*b.N],c.w[idx+z*c.N])
    return dict(parents=len(ids),changed_parent_anchors=int(affected.sum()),active=f.stats[-1]['final'],old_block_exact=True,
        max_nonadditive=float(np.max(abs(both-change1-change2))))
if __name__=='__main__':
    d=compare();print(d);save(outdir('sparse')/'locality.json',d)
