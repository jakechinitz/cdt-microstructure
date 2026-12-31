"""Actual matched thin slices, direct contraction. No conclusion about the large hump."""
from weights import *
from collections import Counter
def reorder(T):
    t=set(map(tuple,T));stack=[]
    while len(t)>5:
        vertex=next(i for i,n in Counter(it.chain.from_iterable(t)).items() if n==4)
        star={q for q in t if vertex in q}
        base=tuple(sorted(set(it.chain.from_iterable(star))-{vertex}))
        assert base not in t and len(base)==4
        t=(t-star)|{base}
        stack.append(vertex)
    mapping={v:k for k,v in enumerate(sorted(set(it.chain.from_iterable(t)))+stack[::-1])}
    return sorted(tuple(sorted(mapping[i] for i in a)) for a in T)
def main():
    z=json.load(open('coeffs.json'))
    out=[]
    for j in range(2):
        rows={r['t']:r for r in map(json.loads,open(f'fast32_{j+1}.jsonl'))}
        got=set()
        for t,r in rows.items():
            for k,(n,u,p,d) in enumerate(r['meta']):
                if n!=20 or u!=10 or d in got:continue
                tet,L,meta=extract(*pu.new('final',t,j));S=reorder(tet[L==k])
                deg=sorted(Counter(it.chain.from_iterable(S)).values())
                assert max(deg)==d
                ans=dict(web=j+1,sweep=t,layer=k,orders=deg)
                for c,params in cases.items():
                    W=tc.tensor(1,*params)
                    a=tc.contract(S,W);b=tc.contract(S,W,True)
                    assert abs(a/b-1)<1.e-11
                    ans[c]=[math.log(a)-20*z[c]['bulk'],np.dot(r['counts'][k],z[c]['w'])]
                print(ans,flush=True);out.append(ans);got.add(d)
            if len(got)==2:break
    with open('thin.json','x') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
