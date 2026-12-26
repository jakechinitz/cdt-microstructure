import numpy as np,time
from grow import *
from fast import quick
rng=np.random.default_rng(2);W=np.load('native_40.npz')['W'].astype(np.int64);t=time.time();same=tot=blocked=diffr=0;near=0
def fits(s,f,m,o0):   # join on row f, then the same swap (new row number shifted)
    o=len(s);b=join(s,f);c=[z for z in moves(b,o,f)[1:] if z[0]==m[0] and z[1]-o==m[1]-o0 and tuple(z[2:])==tuple(m[2:])]
    return change(b,c[0]) if c else None
while tot<300 and time.time()-t<40:
    s=W[rng.integers(len(W))];o=len(s);P=[]
    for _ in range(12):
        f=int(rng.integers(o));m=moves(join(s,f),o,f)[1:]
        if m:P.append((f,m[rng.integers(len(m))]))
        if len(P)==2:break
    if len(P)<2:continue
    (f1,m1),(f2,m2)=P
    if len({f1,m1[0],f2,m2[0]})<4:near+=1;continue
    tot+=1;a=fits(s,f1,m1,o);ab=fits(a,f2,m2,o) if a is not None else None;b=fits(s,f2,m2,o);ba=fits(b,f1,m1,o) if b is not None else None
    assert a is not None and b is not None
    if ab is None or ba is None:
        blocked+=1;diffr+=(ab is None)!=(ba is None);continue
    same+=np.array_equal(quick(ab)[0],quick(ba)[0])
print('pairs of joins on four different links: %d | both orders allowed and same web %d | second join no longer allowed in at least one order %d (allowed in only one order: %d) | pairs sharing a link, not used: %d'%(tot,same,blocked,diffr,near))
