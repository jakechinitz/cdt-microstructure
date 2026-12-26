from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent))
from ensemble import *
from scipy.optimize import minimize
from collections import defaultdict
ij=list(combinations(range(5),2));i,j=np.array(ij).T
tr=list(combinations(range(5),3))
TE=np.array([[ij.index((a,b)),ij.index((b,c)),ij.index((a,c))] for a,b,c in tr])
opp=np.array([[k for k in range(5) if k not in h] for h in tr])
B=np.vstack((-np.ones((1,4)),np.eye(4)))
D=np.eye(5)[1:]-np.eye(5)[0]
C=np.linalg.qr(D.T)[0].T
def gram(l,U=D):
    z=np.zeros((*l.shape[:-1],5,5));z[...,i,j]=z[...,j,i]=l
    return -.5*(U@z@U.T)
def radial(d):return 4*sum(y*y for y in d)-sum(d)**2
def paths(w,edges):
    t=w.ticks()
    arr=defaultdict(list)
    for (a,k),b in w.arrows.items():arr[a].append((b,k))
    # Enumerate every displacement, separating unit-only paths.
    nn=len(w.pts)
    unit=np.full(len(edges),-1);allpaths=unit.copy();issues=[[],[]]
    @lru_cache(None)
    def inc(d,k):return d[:k]+(d[k]+1,)+d[k+1:]
    @lru_cache(None)
    def r(a,b):
        if a==b:return (((0,0,0,0),True),)
        if t[a]>=t[b]:return ()
        z=set()
        for v,k in arr[a]:
            if t[v]>t[b] or (t[v]==t[b] and v!=b):continue
            for d,u in r(v,b):z.add((inc(d,k),u and t[v]==t[a]+1))
        return tuple(z)
    for q,(a,b) in enumerate(edges.tolist()):
        if t[b]==t[a]+1:
            unit[q]=allpaths[q]=3;continue
        p=r(a,b)
        if len(p)==1:
            d,u=p[0];allpaths[q]=radial(d)
            if u:unit[q]=allpaths[q]
        else:
            for h,ar in enumerate([unit,allpaths]):
                d={s for s,u in p if u or h}
                if len(d)>1:issues[h].append((a,b,sorted(d)))
                if d:ar[q]=min(map(radial,d))
        if q%1000==0 and r.cache_info().currsize>150000:r.cache_clear()
    r.cache_clear()
    return unit,allpaths,issues
def geometry(n,spots,L):
    w=History(n,L+5,spots);t=w.ticks()
    V=np.array([v for v,p in w.P if t[v[0]]<L])
    tt=np.array([t[k] for k in range(len(w.pts))]);nv=len(tt)
    ue,inv=np.unique((V[:,i]*nv+V[:,j]).ravel(),return_inverse=True)
    edges=np.stack((ue//nv,ue%nv),axis=1)
    pi=inv.reshape(-1,10)
    unit,full,issues=paths(w,edges)
    T=tt[edges[:,1]]-tt[edges[:,0]]
    assert np.all(T>0)
    assert all(np.all(z==3) for z in [unit[T==1]])
    m=np.bincount(pi.ravel(),np.tile(j-i,len(pi)))/np.bincount(pi.ravel())
    r=dict(V=V,tt=tt,edges=edges,T=T,pi=pi,unit=unit,full=full,seed=m*(4-m)/3,issues=issues,L=L,n=n,spots=spots)
    return r
def check(g,spat):
    pi=g['pi'];t=g['T']**2/9
    mins=np.array([np.inf,np.inf,np.inf]);bad=np.zeros(3,int)
    for p in np.array_split(pi,1+len(pi)//12000):
        e=np.linalg.eigvalsh(gram((spat+t)[p],C))
        l=np.linalg.eigvalsh(gram((spat-t)[p],C))
        a=np.array([e[:,0],-l[:,0],l[:,1]])
        mins=np.minimum(mins,a.min(axis=1));bad+=(a<=1e-9).sum(axis=1)
    return mins,bad
def inspect(g):
    u=g['unit'];f=g['full'];free=u<0
    print('edges',len(f),'free',sum(free),'unreachable',sum(f<0),'ambig',[(len(z),z[:1]) for z in g['issues']])
    print('free gap',Counter(zip(g['T'][free].tolist(),f[free].tolist(),np.round(g['seed'][free],4).tolist())).most_common(10))
    for s in [np.where(free,g['seed'],u/3),f/3]:
        print(check(g,s))
def cases():
    return [(4,[o],'45'),(5,[o],'56')]+[(4,[o,(*d[:3],8)],''.join(map(str,d))) for d in sorted(classes(4))]
if __name__=='__main__':
    for n,spots,k in (cases()[z] for z in [0,2,3]):
        print(k);inspect(geometry(n,spots,34))
