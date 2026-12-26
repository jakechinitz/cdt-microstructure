import sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from evaluate import *
from fractions import Fraction
def catalog(n,spots,L):
    w=History(n,L+5,spots);t=w.ticks()
    V=np.array([v for v,p in w.P if t[v[0]]<L]);tt=np.array([t[k] for k in range(len(w.pts))]);nv=len(tt)
    ue,inv=np.unique((V[:,i]*nv+V[:,j]).ravel(),return_inverse=True)
    edges=np.stack((ue//nv,ue%nv),axis=1);pi=inv.reshape(-1,10)
    T=tt[edges[:,1]]-tt[edges[:,0]]
    return dict(V=V,tt=tt,edges=edges,T=T,pi=pi,L=L,n=n,spots=spots),w
def shortest(g,w):
    # Keep every path count, including slower arrows. Equivalent paths aggregated.
    t=w.ticks();arr=[[] for v in t]
    for (a,k),b in w.arrows.items():arr[a].append((b,k))
    @lru_cache(None)
    def inc(d,k):return d[:k]+(d[k]+1,)+d[k+1:]
    @lru_cache(None)
    def r(a,b):
        if a==b:return (0,((0,0,0,0),))
        z=set();m=10000
        for v,k in arr[a]:
            if v==b:return 1,(inc((0,0,0,0),k),)
            if t[v]>=t[b]:continue
            h,c=r(v,b)
            if h+1>m:continue
            if h+1<m:m=h+1;z.clear()
            z.update(inc(d,k) for d in c)
        return m,tuple(sorted(z))
    m=len(g['T']);R=np.empty((m,3),int)
    tie=[]
    for k,(a,b) in enumerate(g['edges'].tolist()):
        if t[b]==t[a]+1:R[k]=(1,3,3);continue
        h,S=r(a,b)
        assert S and h<=t[b]-t[a]
        v=list(map(radial,S))
        R[k]=(h,min(v),max(v))
        if len(S)>1:tie.append(dict(index=k,edge=[a,b],ticks=[t[a],t[b]],paths=S,radii3=v))
        if k%2000==0 and r.cache_info().currsize>150000:r.cache_clear()
    r.cache_clear()
    return R,tie
def metric(g,R,which):
    s=R[:,which]/3
    e,b=check(g,s)
    neg=rank4=0
    for h in np.array_split(g['pi'],1+len(g['pi'])//10000):
        ev=np.linalg.eigvalsh(gram(s[h],C))[:,0]
        neg+=int((ev< -1e-8).sum());rank4+=int((ev>1e-8).sum())
    d=dict(e=e.tolist(),bad=b.tolist(),neg=neg,rank4=rank4)
    if not any(b):
        d.update(score(g,s))
        assert min(d['extent'])>4 and max(d['extent'])<g['L']-1
    return d
def rim(g,R):
    import sympy as sp
    rows=json.loads(sorted((base.parent/'Rim').glob('forms_5_*.json'))[-1].read_text())
    where={tuple(v):k for k,v in enumerate(g['V'].tolist())}
    out=[]
    for k in [4,5,6,10,11,12,15,16,18,20,21,23]:
        f=rows[k];p=g['pi'][where[tuple(f['points'])]]
        M=sp.zeros(5)
        for h,(a,b) in enumerate(ij):M[a,b]=M[b,a]=3*int(R[p[h],1])
        P=sp.Matrix(D.astype(int));H=-P*M*P.T
        out.append(dict(ix=k,det=int(H.det()),S9=(R[p,1]*3).tolist(),changed=[int(j) for j,u in enumerate(f['unit']) if u>=0 and u!=R[p[j],1]]))
    return out
def run(n,spots,label,L=34):
    g,w=catalog(n,spots,L)
    R,ties=shortest(g,w);diff=int(sum(R[:,1]!=R[:,2]))
    z=dict(n=n,m=n+len(spots),spots=spots,label=label,L=L,edges=len(R),pieces=len(g['pi']),maxpath=int(max(R[:,0])),ties=ties,diff=diff,low=metric(g,R,1))
    if diff:z['high']=metric(g,R,2)
    if label=='56':z['rim']=rim(g,R)
    print(label,len(ties),diff,[(k,z[k]['bad'],z[k]['neg'],z[k]['rank4'],round(z[k].get('raw',0),6)) for k in ['low','high'] if k in z],flush=True)
    with (base/datetime.now().strftime('table_'+label+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(z,f)
def lags(lag=3):
    offsets=Counter(tuple(sorted(v)) for v in product(range(4),repeat=4) if sum(v)%4==lag%4)
    return [(4,[o,(*v[:3],8+lag)],'d'+''.join(map(str,v)),64*c) for v,c in sorted(offsets.items())]
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='target':run(4,[o,(2,1,3,11)],'target')
        elif arg=='delays':
            for n,spots,name,num in lags():run(n,spots,name);gc.collect()
        elif arg.startswith('w'):run(int(arg[1:]),[o],arg,38)
        else:run(*cases()[int(arg)])
        gc.collect()
