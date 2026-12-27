from native import *
from fans import fans
from pathlib import Path
import json
from functools import lru_cache
@lru_cache(None)
def template():
    z=build(range(3));P=set(z.pieces())
    Q=set(map(tuple,json.loads((Path(__file__).parent/'three_0.75_0.json').read_text())))
    return [[tuple(z.id[i] for i in s) for s in sorted(A)] for A in [P-Q,Q-P]]
def repair(w,P,d,u=O):
    if len(d)==3:
        perm=list(d)+list(set(range(4))-set(d))
        def ident(v,t):
            a=list(u);b=[0]*4
            for l,j in enumerate(perm):a[j]+=v[l];b[j]=t[l]
            return w.ix[tuple(a),tuple(b)]
        old,new=[{tuple(sorted(ident(*z) for z in p)) for p in a} for a in template()]
        if old<=set(P) and not set(P)&new:return sorted((set(P)-old)|new)
        return
    if len(d)==4:
        a=w.ix[u,O];b=w.ix[tuple(j+1 for j in u),O]
        star={p for p in P if a in p and b in p}
        link=set(sum(star,()))-{a,b}
        if len(star)!=4 or len(link)!=4:return
        new={tuple(sorted(link|{i})) for i in [a,b]}
        if set(P)&new:return
        return sorted(set(P)-star|new)
    return P
def analyze(w,P,Q):
    a=verify(w,P,Q) if P!=Q else audit(w,Q)
    B,L,h=measures(w,Q)
    assert a['bad_e']==a['bad_l']==a['bad_walls']==a['missing']==h['disjoint_rings']==0
    assert a['indeg']<=4 and a['outdeg']<=4
    assert abs(a['cost']-h['interior'])<1.e-7
    return dict(a,**h)
def run():
    with open('junctions.csv','x',newline='') as out:
        for R in [3.4,4.]:
            for k in [1,2,3,4]:
                for d in comb(range(4),k):
                    w=build(d,R);P=w.pieces()
                    Q=repair(w,P,d)
                    assert Q is not None,(d,R)
                    s=analyze(w,P,Q)
                    z=dict(R=R,d=''.join(map(str,d)),removed=len(set(P)-set(Q)),added=len(set(Q)-set(P)),**s)
                    # Ensure the same fields including an unrepaired complex.
                    z['volume_diff']=s.get('volume_diff',0.)
                    if out.tell()==0:
                        writer=csv.DictWriter(out,fieldnames=z);writer.writeheader()
                    writer.writerow(z);out.flush()
                    print(d,R,z['cost'],flush=True)
if __name__=='__main__':run()
