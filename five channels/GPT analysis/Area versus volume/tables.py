import pandas as pd,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
d=pd.concat([pd.read_csv(p) for p in sorted(root.glob('webs*.csv'))])
d=d.merge(pd.read_csv(root/'ordered.csv'),how='inner',on=['size','slot','sweep','layer','cut','nf','n'],validate='one_to_one')
assert len(d)==720
d['type']=np.where(d.cut=='spectral','spectral','ball')
d['regular']=(d.bad_edge==0)&(d.bad_vertex==0)&(d.components==1)
d['sphere']=d.regular&(d.chi==2)
d['half']=1+(d.sweep>150000).astype(int)
def agree(a,b):
    return np.abs(a-b)<=.10*np.minimum(a,b)
d['consistent']=agree(d.tube3_2,d.tube3_3)&agree(d.ray_2,d.ray_3)&agree(d.tube3_2,d.ray_2)&agree(d.tube3_3,d.ray_3)
key=['size','slot','type']
c=['n','nf','regular','sphere','consistent','star','face','bound']+[f'{a}_{i}' for a in ['tube3','ray','flux'] for i in range(4)]
def mean(x):
    return x.groupby(key+['half','sweep'])[c].mean()
series=mean(d)
a=series.groupby(level=key).mean()
if __name__=='__main__':
    print(a.round(3).to_string())
    print('regular only')
    print(mean(d[d.regular]).groupby(level=key).mean()[['sphere','star','face','bound','tube3_2','tube3_3','ray_2','ray_3']].round(3).to_string())
    print('regular and incidence bound >1',d[d.regular].groupby(key).bound.agg(['min','median','count',lambda x:(x>1).sum()]))
    print('all regular',d.regular.sum(),'all numerical pass',d.consistent.sum())
    for i in range(4):
        e=abs(d[f'tube3_{i}']/d[f'tube5_{i}']-1)
        print(i,e.count(),e.mean(),e.max())
    print('32 regular spectral')
    print(d[d.regular&(d['size']==32)&(d.type=='spectral')][['n','nf','star','face','bound','tube3_0','ray_0','tube3_2','tube3_3','ray_2','ray_3']].agg(['mean','median','min','max']).round(3))
    for name,x in [('summary',a),('by_checkpoint',series),('by_half',series.groupby(level=key+['half']).mean()),('ranges',series.groupby(level=key).agg(['min','max'])),('regular',mean(d[d.regular]).groupby(level=key).mean())]:
        x.to_csv(root/(name+'.csv'),mode='x')
