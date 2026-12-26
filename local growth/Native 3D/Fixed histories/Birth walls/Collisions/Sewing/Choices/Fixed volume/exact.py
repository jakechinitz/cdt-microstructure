from library import *
def algebra(rows):
    output=[]
    for j in (0,1):
        cols=[{'1':str(n**3)} for n in (4,5,6)]+[a['rules'][j]['coeff'] for a in rows]
        labels=sorted(set().union(*cols),key=int)
        X=sp.Matrix([[1]*3+[a['L'] for a in rows]]+[[sp.Rational(z.get(i,0)) for z in cols] for i in labels])
        assert all(e>=0 for e in X)
        Y=sp.Matrix.hstack(*X.nullspace())
        y=(sp.Matrix([[91,-152,61]+[0]*10,[0]*10+[1,-2,1]])).T
        assert X.rank()==11 and X*y==sp.zeros(X.rows,2)
        other=set().union(*(set(r['rules'][1-j]['coeff']) for r in rows))
        only=sorted((set.intersection(*[set(z) for z in cols[3:]])-other),key=int)
        output.append(dict(q=rows[0]['rules'][j]['q'],radicals=labels,rank=X.rank(),nullspace=y.T.tolist(),exclusive=only))
    return output
def count_angular(stats):
    # Reduce each full 2pi area or wedge term to rank gaps.
    # A whole turn takes the area of that triangle. For each wedge retain
    # the five simplex ranks plus the triangle position up to time reversal.
    V,F,H,_=stats
    wedges=Counter()
    for (h,vis),c in F.items():
        rev=tuple(h[-1]-v for v in h[::-1])
        for ix in combinations(vis,3):
            wedges[min((h,ix),(rev,tuple(4-v for v in ix[::-1])))]+=c
    areas=Counter()
    for (i,k),c in H.items():areas[min(i,k-i),k]+=c
    return areas,wedges
def prove(rows):
    v=[]
    for a in rows[-3:]:
        p=tuple(map(int,a['label'][:3]))+(8,)
        w=History(4,39,[o,p]);Z=aggregate(w,34)
        v.append(count_angular(Z))
        del w;gc.collect()
    for i in (0,1):
        dif=[v[0][i][z]-2*v[1][i][z]+v[2][i][z] for z in set.union(*(set(x[i]) for x in v))]
        print(i,len(dif),sum(abs(y) for y in dif),flush=True)
        assert not any(dif)
    return [len(v[0][i]) for i in (0,1)]
if __name__=='__main__':
    rows=load()
    d=dict(matrices=algebra(rows),angular_identity=prove(rows))
    print(d)
    with (root/datetime.now().strftime('exact_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(d,f,default=int,indent=1)
