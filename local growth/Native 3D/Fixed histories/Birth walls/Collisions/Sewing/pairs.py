"""Two simultaneous anchors, quotient by translations, axis permutations and exchange.
Compress the Regge sum by tick patterns, checking against previous full hinge sums.
"""
from run import *
import shape as engine
from functools import lru_cache
base_len=engine.length
@lru_cache(None)
def ext(m,k):
    if not isinstance(k,tuple):return base_len(m,k)
    r=k[0]
    c=[Q(10,9)]+[Q(-2,9)]*4
    for i in range(5,m):
        c.append(r*c[-5]-(1-r)*sum(c[-4:])/2)
    return m*c[0]+2*sum((m-i)*c[i] for i in range(1,m))
def aggregate(w,L):
    t=w.ticks();vol=Counter();F=Counter();H=Counter()
    hinges=set();walls={};null=0;low=4;high=L-1
    for f,p in w.P:
        a,b=t[f[0]],t[f[-1]]
        if a>=L:continue
        assert b<L+4
        h=tuple(t[v]-a for v in f)
        assert all(x<y for x,y in zip(h,h[1:]))
        vol[h]+=1
        for i in range(5):
            g=f[:i]+f[i+1:]
            if g in walls:
                prev=walls.pop(g)
                if t[g[-1]]-t[g[0]]==3:
                    assert min(prev,t[f[i]])<t[g[0]] and max(prev,t[f[i]])>t[g[-1]]
                    null+=1
            else:walls[g]=t[f[i]]
        if b<low or a>high:continue
        vis=tuple(i for i,v in enumerate(f) if low<=t[v]<=high)
        if len(vis)<3:continue
        F[h,vis]+=1
        for i,j,k in combinations(vis,3):
            hinges.add((f[i],f[j],f[k]))
    assert all(t[f[0]]==0 or t[f[0]]==L for f in walls)
    for a,b,c in hinges:H[t[b]-t[a],t[c]-t[a]]+=1
    return vol,F,H,null
def evaluate(stats,k):
    vol,F,H,null=stats
    terms=[]
    for (j,l),n in H.items():
        a,b,c=map(lambda x:float(ext(x,k)),(j,l,l-j))
        terms.append(2*math.pi*n*math.sqrt(4*a*b-(a+b-c)**2)/4)
    for (h,vis),n in F.items():
        for key,area,angle in engine.shape(h,k)[-1]:
            if all(i in vis for i in key):terms.append(-n*area*angle)
    return dict(angular=.04593*math.fsum(terms),V4=math.fsum(engine.shape(h,k)[2]*n for h,n in vol.items()))
def classes(n):
    ctr=Counter()
    for v in product(range(n),repeat=4):
        if sum(v)%n:continue
        rep=min(tuple(sorted(v)),tuple(sorted((-x)%n for x in v)))
        ctr[rep]+=1
    return ctr
def batch(out):
    engine.length=ext
    n=4;o=(0,0,0,8);L=34
    total=0;rows=[]
    for d,num in [(None,1)]+sorted(classes(n).items()):
        B=[o] if d is None else [o,(*d[:3],8)]
        # Count marked placements before dividing by the regular past group.
        mult=64*num//(1 if not d or not any(d) else 2)
        if d is not None:total+=mult
        w=History(n,L+5,B)
        t=w.ticks();a=aggregate(w,L)
        # All labels refer to the first undisturbed layer. Check the poles.
        inn=Counter(w.arrows.values())
        poles=Counter(v for (v,i),u in w.arrows.items() if t[u]==9 and inn[u]==1)
        assert set(poles)=={w.ids[x,zero] for x in B}
        assert sum(z==L for z in t.values())==(n+len(B))**3
        R=dict(d=d,placements=mult,C=(24*64)//mult,pieces=sum(a[0].values()),null=a[3])
        assert R['C']*mult==24*64
        for key,k in [('default',4),('short',3),('lag5zero',(Q(-2,3),)),('plus',(Q(2,3),))]:
            R[key]=evaluate(a,k)
        if d is None:
            R['sensitivity']={}
            for p in range(-9,10):R['sensitivity'][str(p)]=evaluate(a,(Q(p,10),))
            assert abs(R['default']['angular']+11.089954782748254)<1e-7
        elif not any(d):assert abs(R['default']['angular']-4.180328149308944)<1e-7
        print(d,mult,[(k,round(R[k]['angular'],4)) for k in ('default','short','lag5zero','plus')],flush=True)
        rows.append(R)
        with (out/'stream.jsonl').open('a') as f:print(json.dumps(R),file=f)
        del w,a;gc.collect()
    assert total==2080
    with (out/'pairs.json').open('x') as f:json.dump(rows,f,indent=2)
if __name__=='__main__':
    out=here/datetime.now().strftime('pairs_%Y%m%d_%H%M%S_%f');out.mkdir()
    print(out);batch(out)
