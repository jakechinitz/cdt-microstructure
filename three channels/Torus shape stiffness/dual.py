"""Geometry-only comparison of two instruments. No physical stiffness fit."""
from standards import *
import wind
def dualenergy(n,E,T,W):
    # Coordinates of the vertices of a tetrahedron relative to its first
    # vertex in the chosen integer cocycle, defined up to an additive gauge.
    key=E[:,0]*n+E[:,1]
    Y=np.zeros((len(T),4,3),np.int64)
    Y[:,1:]=W[np.searchsorted(key,T[:,0,None]*n+T[:,1:])]
    F=np.array(list(itertools.combinations(range(4),3)))
    faces=T[:,F]
    c=faces[:,:,0]*n*n+faces[:,:,1]*n+faces[:,:,2]
    o=np.argsort(c.ravel()).reshape(-1,2)
    C=c.ravel()[o]
    assert np.all(C[:,0]==C[:,1]) and min(np.diff(C[:,0]))>0
    x=Y[:,F].reshape(-1,3,3)[o]
    shift=x[:,0]-x[:,1]
    assert np.all(shift==shift[:,0:1])
    L=o//4;w=shift[:,0]
    assert index3(cycles(len(T),L,w))==1
    B=sp.csr_matrix((np.tile([-1.,1.],len(L)),L.ravel(),np.arange(0,2*len(L)+1,2)),shape=(len(L),len(T)))[:,1:]
    z=w-B@spsolve((B.T@B).tocsc(),B.T@w)
    assert abs(B.T@z).max()<1e-8
    return z.T@z
def collect(sw):
    # Use the exact archive loader, intercept only the already audited
    # per-slice assembly. Source arrays never leave the process.
    found=[]
    orig=wind.energy;write=wind.save
    def both(n,E,T,W,direct=False):
        m,r=orig(n,E,T,W,direct)
        if direct:found.append((m,dualenergy(n,E,T,W)))
        return m,r
    def discard(path,obj):
        previous=json.loads((here/path).read_bytes())
        assert previous['source']==obj['source'] and previous['layers']==obj['layers']
    try:
        wind.energy=both;wind.save=discard
        archived(sw)
    finally:
        wind.energy=orig;wind.save=write
    assert len(found)==16
    diff=np.sqrt([ds(a,b)/3 for a,b in found])
    pair=np.sqrt([[ds(a,b) for a,b in zip(found[j-1],found[j])] for j in range(16)])
    ratio=np.linalg.norm(pair[:,1])/np.linalg.norm(pair[:,0])
    result=dict(sw=sw,median=np.median(diff),max=np.max(diff),over=int((diff>.1).sum()),step_ratio=ratio)
    print(result,flush=True)
    save(f'dual_{sw}.json',dict(summary=result,errors=diff,step_lengths=pair))
if __name__=='__main__':
    job=guard.limit()
    for w in [1000,2500,6000]:collect(w)
