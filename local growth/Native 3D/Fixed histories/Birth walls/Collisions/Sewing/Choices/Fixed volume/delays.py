"""Additional sensitivity trial. The lag here is on the original anchor chart."""
from ensemble import *
def test(rows):
    matrices=[]
    for j in (0,1):
        cols=[{'1':str(n**3)} for n in (4,5,6)]+[a['rules'][j]['coeff'] for a in rows]
        labels=sorted(set().union(*cols),key=int)
        X=sp.Matrix([[1]*3+[a['L'] for a in rows]]+[[sp.Rational(z.get(i,0)) for z in cols] for i in labels])
        other=set().union(*(set(r['rules'][1-j]['coeff']) for r in rows))
        exclusive=sorted((set.intersection(*[set(z) for z in cols[3:]])-other),key=int)
        result=dict(rank=X.rank(),columns=len(cols),exclusive=exclusive,kernel=[])
        A=np.array([0.]*3+[r['rules'][j]['A'] for r in rows])
        for z in X.nullspace():
            g=sp.ilcm(*(int(i.q) for i in z));v=[int(t*g) for t in z]
            short={str(a):c for a,c in enumerate(v) if c}
            result['kernel'].append(dict(counts=short,angular=float(A@v)))
        matrices.append(result)
        print(j,len(cols),X.rank(),exclusive, [(h['counts'],round(h['angular'],6)) for h in result['kernel']][:8],flush=True)
    return matrices
if __name__=='__main__':
    rows=load()
    import sys
    stage=int(sys.argv[1]) if len(sys.argv)>1 else 1
    forward=stage>=3
    if forward:
        base=next(root.glob('delays_*/rank2.json')).parent
        rows+=list(map(json.loads,(base/'extra.jsonl').read_text().splitlines()))
    out=root/datetime.now().strftime('delays_%Y%m%d_%H%M%S');out.mkdir()
    print(out)
    with (out/'extra.jsonl').open('x') as f:
        if stage==4:
            prev=next(root.glob('delays_*/rank3.json')).parent
            rows+=list(map(json.loads,(prev/'extra.jsonl').read_text().splitlines()))
        for lag in ((stage,) if forward else (1,2)):
            offsets=Counter(tuple(sorted(v)) for v in product(range(4),repeat=4) if sum(v)%4==lag%4)
            for d,mult in sorted(offsets.items()):
                k='lag'+str(lag)+'_'+''.join(map(str,d))
                r=collect(4,[o,(*d[:3],8+lag)],64*mult,k,40 if stage==4 else 34)
                rows.append(r)
                print(json.dumps(r),file=f,flush=True)
                print(k,r['end'],[round(z['A'],3) for z in r['rules']],flush=True)
                gc.collect()
            with (out/f'rank{lag}.json').open('x') as g:json.dump(test(rows),g,indent=2)
