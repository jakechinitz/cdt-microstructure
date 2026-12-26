"""Two by two decomposition. Off-diagonal entries are diagnostics only."""
from ensemble import *
if __name__=='__main__':
    R=load();rows=[]
    for D in (136,204,272,340,408):
        for j in [0,1]:
            T=info(R,j,D,125,.001)
            X,C,S,V=T
            for l in [0,1]:
                v,a,c=tables(R,l)
                alt=X[:,:3]@[64,125,216]+X[:,3:]@v
                for policy in ('both','distinct'):
                    r,z=measure((X,C,X[:,3:]@a,V),l,D,125,.001,policy,'action')
                    r['volume_rule']=str(lengths[j])
                    if z:
                        I,p=z
                        r['mean_other_volume']=float(p@alt[I])
                        r['n_in_both']=int((abs(alt[I]-125*D)<=.001*125*D+1.e-8).sum())
                    if z and policy=='both': print(D,j,l,round(r['episodes'],4),round(r['any_repeat'],5),r['n_in_both'],flush=True)
                    rows.append(r)
            del T,X,C,V,S;gc.collect()
    csvout(root/datetime.now().strftime('cross_%Y%m%d_%H%M%S.csv'),rows)
