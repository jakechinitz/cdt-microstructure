from pathlib import Path
import numpy as np, pandas as pd
out=Path(__file__).resolve().parent
def dataset(prefix):
    a=pd.read_csv(out/(prefix+'.csv'))
    b=pd.read_csv(out/('audit_'+prefix+'.csv'))
    d=a.merge(b,on=['id','branch','rank','step','layer','n','largest'],validate='many_to_one')
    assert len(d)==10*len(b)==len(a)
    d['group']=d.branch.map(lambda x:'inherited 64k' if x.startswith('C') else x.split('-')[0])
    d['half']=1+(d.groupby('branch').step.rank(method='dense')>5).astype(int)
    d['coverage']=d.area.notna().astype(float)
    d['regular_area']=d.area.where(d.regular==1)
    d['regular_large']=d.area.where((d.regular==1)&(d.max_mass<=1/3))
    d['ac_bound']=d.retain*d.max_ac
    return d
d=dataset('sample');ref=dataset('controls')
f=d[d.target==1].copy()
fields=['n','largest','ten','twenty','thirty','third','scaled','area','regular','ac','err4','err16','err64']
def save(x,name):
    x.to_csv(out/(name+'.csv'),mode='x')
if __name__=='__main__':
    print(f.groupby('group')[fields].mean().round(4).to_string())
    print(f.groupby('branch')[['ac','err64','largest']].mean().round(4))
    print(ref.query('target==64').groupby('branch')[['retain','area','scaled','ac','err64']].mean().round(4))
    print(d.query('target==64').groupby('group')[['retain','area','regular','regular_area','regular_large','gap_ratio','ac_bound']].mean().round(4))
    print('no feasible cut',d[d.area.isna()][['branch','step','rank','target','max_mass']])
    print(f.groupby('group')[['third','twenty','thirty']].sum())
    print(f.groupby('group')[['n','largest','ac']].agg(['min','max']).round(4))
    save(f.groupby(['branch','step'])[fields].mean(),'checkpoints')
    save(f.groupby(['branch','half'])[fields].mean(),'halves')
    save(f.groupby('branch')[fields].mean(),'branches')
    save(f.groupby('group')[fields].mean(),'groups')
    save(f.groupby('branch')[fields].agg(['min','max']),'slice_ranges')
    save(f.groupby(['branch','step'])[fields].mean().groupby(level=0).agg(['min','max']),'checkpoint_ranges')
    save(d.groupby(['group','target'])[['area','regular','regular_area','regular_large','max_mass','retain','gap_ratio','ac_bound','coverage']].mean(),'blocking')
    save(ref.groupby(['branch','target'])[['n','area','largest','retain','gap_ratio','ac','err64']].mean(),'reference')
    print('by half')
    print(f.groupby(['group','half'])[['largest','area','scaled','ac']].mean().round(4))
