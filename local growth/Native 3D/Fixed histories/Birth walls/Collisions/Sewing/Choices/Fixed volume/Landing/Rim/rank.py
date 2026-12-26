from patch import *
from fractions import Fraction
def exact(v):
    M=sp.zeros(5)
    for k,(a,b) in enumerate(ij):
        M[a,b]=M[b,a]=sp.Rational(Fraction(float(v[k])).limit_denominator(1000))
    P=sp.Matrix(D.astype(int))
    H=-P*M*P.T/2
    return H
def main():
    g=gather(5);s=resolve(g)[0];q=label(g,s)
    w,keys,cnt=setup()
    lookup={tuple(row):ix for ix,row in enumerate(keys)}
    seen=defaultdict(set)
    for row in g['pi']:
        v=tuple(q[row])
        if v in lookup:seen[lookup[v]].add(tuple(g['T'][row]))
    bad=np.zeros(len(keys),bool);out=[]
    for k,row in enumerate(keys):
        assert len(seen[k])==1
        T=np.array(next(iter(seen[k])),int)
        X=exact((row-T*T)/9)
        E=exact(row/9)
        R=exact((row-2*T*T)/9)
        assert E.is_positive_definite and R.det()<0
        assert (E-X).rank()==1
        bad[k]=X.det()!=0
        out.append(dict(ix=k,T=T.tolist(),nine_q=row.tolist(),det_spatial=str(X.det()),det_e=str(E.det()),det_l=str(R.det()),proper_time_ratio_sq=str(-E.det()/R.det()),lapse2=str(1/(sp.Rational(1,1)-X.det()/E.det()))))
        print(k,T,X.det(),round(float(1/(1-X.det()/E.det())),4))
    num=cnt[:,bad,:].sum(axis=(1,2));print('bad forms',sum(bad),'stars',sum(num>0),'min',min(num))
    W=target()
    keys[keys==39.666667]=119/3;keys[keys==26.666667]=80/3
    v,a=audit(keys,cnt)
    rows=[dict(area=float(b),deficit=float(d),count=int(y),score=float(b*d*y),bad=int(h),touched=z[2],triangle_type=z[1],wedges=[[int(i),int(j),int(m[i,j])] for i,j in zip(*np.nonzero(m))]) for b,d,y,h,z,m in zip(a,v,w,num,W,cnt)]
    print('angular by bad',sum(row['score'] for row in rows if row['bad']), 'all',sum(row['score'] for row in rows))
    print('by front',[sum(row['score'] for row in rows if row['touched']==j) for j in [0,1,2]])
    print('by face',[sum(row['score'] for row in rows if row['triangle_type']==j) for j in [0,1,2]])
    with (here/datetime.now().strftime('ranks_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(dict(forms=out,stars=rows),f,indent=1)
if __name__=='__main__':main()
