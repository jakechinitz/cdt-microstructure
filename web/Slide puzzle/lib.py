import numpy as np,itertools,collections,time
from scipy.spatial import Delaunay
t0=time.time();n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);E=np.c_[n3,np.ones(4)/3];I4=[tuple(int(a==b) for b in range(4)) for a in range(4)]
add=lambda a,b:(a[0]+b[0],a[1]+b[1],a[2]+b[2],a[3]+b[3]);sub=lambda a,b:(a[0]-b[0],a[1]-b[1],a[2]-b[2],a[3]-b[3])
class Links:
    # moved(v,k) -> extra step or None ; key(a,b) -> cache key and shift
    def __init__(s,extra): s.x=extra;s.d={}
    def nx(s,v,k): w=add(v,I4[k]);e=s.x(v,k);return add(w,e) if e else w
    def pv(s,w,k):
        r=[];v=sub(w,I4[k])
        for e in [(0,0,0,0)]+I4: 
            u=sub(v,e)
            if s.nx(u,k)==w: r.append(u)
        return r
    def fwd(s,a,depth=5):
        if a not in s.d:
            res={a:{(0,0,0,0)}};fr=dict(res)
            for _ in range(depth):
                new=collections.defaultdict(set)
                for x,S in fr.items():
                    for k in range(4):
                        y=s.nx(x,k)
                        if y in res: continue
                        for q in S: new[y].add(add(q,I4[k]))
                res.update(new);fr=new
            s.d[a]=res
        return s.d[a]
    def both(s,a,b):
        fr={a:{(0,0,0,0)}};seen={a}
        for _ in range(5):
            new=collections.defaultdict(set)
            for x,S in fr.items():
                for k in range(4):
                    for sg,l in ((1,[s.nx(x,k)]),(-1,s.pv(x,k))):
                        for y in l:
                            if y in seen: continue
                            for q in S: z=list(q);z[k]+=sg;new[y].add(tuple(z))
            if b in new: return new[b]
            seen.update(new);fr=new
        return None
    def sp(s,a,b): # squared space part, a not later than b
        ta,tb=sum(a),sum(b)
        if ta>tb or (ta==tb and a>b): a,b=b,a
        r=s.fwd(a).get(b) if sum(b)>sum(a) else None
        r=r or s.both(a,b)
        return np.nan if not r else (np.mean([np.array(q)@n3 for q in r],0)**2).sum()
def eigs(D,tk): # D (N,5,5) space parts, tk (N,5)
    t2=(tk[:,:,None]-tk[:,None,:])**2/9;g=lambda l:np.linalg.eigvalsh((l[:,0,1:,None]+l[:,0,None,1:]-l[:,1:,1:])/2)
    return g(D+t2),g(D-t2)
