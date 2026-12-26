"""Is the failure just a momentum injection when sites appear?"""
import front as fr
from front import *
def adjusted(q,g,f):
    out=packet(q,g,f)
    fresh=np.flatnonzero((f.mask&~g.mask).ravel())
    for pos in range(2):
        vals=out[pos,:-1].reshape(2,-1)
        ix=f.anchor[fresh,None]+np.arange(27)
        difference=q[pos,:-1].reshape(2,-1)[:,g.anchor[fresh]]-vals[:,ix].mean(2)
        vals[:,ix]+=difference[:,:,None]
        assert abs(g.vol@q[pos,:-1]-f.vol@out[pos,:-1])<1e-7
    return out
if __name__=='__main__':
    fr.packet=adjusted
    out=output('conserve')
    save(out/'result.json',probe(9,.02,.34))
