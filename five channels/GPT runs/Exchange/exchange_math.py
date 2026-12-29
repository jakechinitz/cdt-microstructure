"""All exchange factors in one module, with no dependency on the move engine."""
import math, numpy as np
# Eight-point alternating contrast after detrending by constant, linear and quadratic terms.
x=np.arange(8,dtype=float)-3.5
s=(-1.)**np.arange(8)
w=(s-x*(s@x)/(x@x))/8
def score(m):
    nv=np.array(m['nv'],float);O=np.array(m['O'],float)
    if len(nv)<8 or min(nv)<=0 or min(O)<=0:raise ValueError('invalid layer data')
    def windows(y):return np.lib.stride_tricks.sliding_window_view(np.r_[y,y[:7]],8)
    taper=np.minimum(1.,windows(nv).min(axis=1)/(.3*nv.max()))
    return float(np.max(np.abs(windows(np.log(O))@w)*taper))
def bias(lam,q):
    # Cap the auxiliary log bias. Zero coefficient gives exactly zero for every web.
    return lam*(min(.25,q)-.125)
def block_ratio(lam,old,new):
    return bias(lam,new)-bias(lam,old)
def swap_ratio(a,b,x,y):
    return block_ratio(a,x,y)+block_ratio(b,y,x)
def probability(logr):
    return math.exp(min(0.,logr))
def accept(logr,u):
    if not math.isfinite(logr):raise ArithmeticError('nonfinite ratio')
    return u<probability(logr)
def bonds(epoch,n):
    return [(i,i+1) for i in range(epoch%2,n-1,2)]
