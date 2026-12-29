"""Read-only replay of the pilot's mixed geometry and probability tables."""
from sampler import groups
from transplant import *
data={(tuple(S),R):(old,new) for R,S,old,new in map(json.loads,open('witnesses.jsonl'))}
pair=json.load(open('pair.json'))
if __name__=='__main__':
    refs={k:A for k,A,_ in groups()}
    ref=refs['extended']
    for S in ref:
        if S!=min(orbit(S)):continue
        w=Patch(S,4.);P=w.pieces()
        if S==(1,2,3):Q=apply(w,P,Patch(S,3.4),pair['old'],pair['new'])
        else:Q=apply(w,P,w,*data[S,4.])
        h=analyze(w,P,Q)
        assert abs(h['cost']-ref[S][0])<1.e-7
        print(S,len(orbit(S)),h['cost'],flush=True)
    weights=list(csv.DictReader(open('weights.csv')))
    for row in csv.DictReader(open('sampler.csv')):
        rows=[x for x in weights if all(x[k]==row[k] for k in ('model','beta','quotient'))]
        A=refs[row['model']]
        assert len(rows)==len(A)==int(row['states'])
        assert max(float(row[f]) for f in ('empty_tv','full_tv'))<.02
        assert float(row['flux'])<1.e-12
        beta=float(row['beta']);q=int(row['quotient'])
        Z=sum(np.exp(beta*c)/mult**q for c,mult in A.values())
        for x in rows:
            S=tuple(map(int,x['state'].split('.'))) if x['state']!='-' else ()
            c,mult=A[S];p=np.exp(beta*c)/mult**q/Z
            assert abs(p-float(x['prob']))<1.e-12
    print('PASS')
