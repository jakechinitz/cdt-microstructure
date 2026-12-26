"""Counterfactual rescore. Swap only the weight of the 0000 transition."""
from ensemble import *
if __name__=='__main__':
    R=load();rows=[]
    assert R[2]['label']=='0000'
    D=408
    for mean in [125,100,150]:
        for j in (0,1):
            X,C,S,V=info(R,j,D,mean,.001)
            for k,l in product([0,1],repeat=2):
                a=tables(R,k)[1];a[2]=tables(R,l)[1][2]
                r,z=measure((X,C,X[:,3:]@a,V),k,D,mean,.001,'both','action')
                r.update(volume_rule=str(lengths[j]),repeat_rule=str(lengths[l]))
                rows.append(r)
                print(mean,j,k,l,round(r['episodes'],4),round(r['any_repeat'],5),flush=True)
            del X,C,S,V;gc.collect()
    csvout(root/datetime.now().strftime('single_term_%Y%m%d_%H%M%S.csv'),rows)
