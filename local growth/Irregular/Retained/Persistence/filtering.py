"""An exploratory symmetric flux correction. The transfer itself is unchanged."""
import pulse
from pulse import *
from numba import float32
@njit(parallel=True)
def code(w,v):
    bins=np.empty(len(v),np.int32)
    for i in prange(len(v)):
        r=w[i].sum()/v[i]
        bins[i]=max(0,int(np.ceil((r-36.)/9.-1.e-10)))
    return bins
@njit(parallel=True)
def sweep(z,adj,w,v,bins,alpha):
    y=np.empty_like(z)
    for i in prange(len(v)):
        # transmit an FP32 pair. Use the same rounded value at both ends.
        a=float32(z[0,i]);b=float32(z[1,i]);s=0.;t=0.
        for k in range(4):
            j=adj[i,k]
            flux=w[i,k]/(36.+9.*max(bins[i],bins[j]))
            s+=flux*(float32(z[0,j])-a)
            t+=flux*(float32(z[1,j])-b)
        y[0,i]=z[0,i]+alpha*s/v[i]
        y[1,i]=z[1,i]+alpha*t/v[i]
    return y
def correct(g,z,passes=(2/3,2/3)):
    bins=code(g.w,g.vol)
    assert bins.max()<=15
    old=z@g.vol
    for alpha in passes:z=sweep(z,g.adj,g.w,g.vol,bins,alpha)
    assert np.max(np.abs(old-z@g.vol)) < 1.e-11*max(1.,len(g.vol)*np.max(np.abs(z)))
    return z
original=pulse.move
def newmove(*args):
    g,z=original(*args)
    return g,correct(g,z)
if __name__=='__main__':
    o=out('flux')
    pulse.move=newmove
    for r in sys.argv[1:]:run(o,45,r)
