from pathlib import Path
import numpy as np,pandas as pd,json
out=Path(__file__).resolve().parent
def assemble(prefix):
    rows=[]
    for p in sorted(out.glob(prefix+'_*.json')):
        j=int(p.stem.split('_')[1])
        for row in json.loads(p.read_text())['rows']:
            row['id']=j
            if prefix=='obs':
                row['group']=row['name'].split('-')[0] if '-' in row['name'] else 'inherited'
            else:row['group']=row['name']
            rows.append(row)
    d=pd.DataFrame(rows).sort_values(['id','mode'])
    d['time_ac_lower']=d['time_ac']
    d['rel_area']=d.cross_area/d.time_area
    for k in [4,8,16,32,64,128,256]:
        d['ok'+str(k)]=(d['tr'+str(k*2)]>=10).astype(int)
        d['supported'+str(k)]=d['ds'+str(k)].where(d['ok'+str(k)]==1)
    return d
d=assemble('obs')
r=assemble('ref')
axis=pd.read_csv(out/'axis.csv')
g=d[d['mode']=='graph'].merge(axis,on=['id','name','step'])
m=d[d['mode']=='metric']
def cv(path):
    c=pd.read_csv(path)
    c['group']=c.branch.map(lambda x:x.split('-')[0] if '-' in x else 'inherited')
    return c
def summarize(df):
    return df.groupby(['group','mode']).mean(numeric_only=True)
def stats(x):
    print(x.round(3).to_string())
if __name__=='__main__':
    assert len(d)==60 and len(r)==15 and len(g)==30
    assert (g.n==g.volume).all() and (g.five<=g['empty']).all()
    assert np.isfinite(d.filter(regex='^(?!supported)').select_dtypes(include=['number'])).all().all()
    pairs=pd.read_csv(out/'pairs.csv')
    assert np.array_equal(pairs.temporal.to_numpy(),g.sort_values('id')['empty'].to_numpy())
    c=cv(out/'core.csv')
    z=g[['id','name','step','K','tr32','tr64','se32']].copy()
    assert (z.tr64>z.K).all()
    z['axis_removed_upper']=-2*np.log2((z.tr64-z.K)/(z.tr32-z.K))
    dest=out/'axis_bound.csv'
    if dest.exists():
        pd.testing.assert_frame_equal(z.reset_index(drop=True),pd.read_csv(dest))
    else:
        z.to_csv(dest,index=False,mode='x')
    summary=summarize(d)
    for name,tab in [('measurements',d),('references',r),('summary',summary.reset_index()),('branches',d.groupby(['name','mode']).mean(numeric_only=True).reset_index()),
                     ('core_groups',c.groupby(['group','probe','t_end'])[['ds','se','trace','core_layers','core_share']].mean().reset_index())]:
        tab.to_csv(out/(name+'.csv'),index=False,mode='x')
    stats(summary[['n','ball','ball_alt','r5','r10','r25','r50','time_area','free_area','free_time','cross_area','cross_time','time_ac','free_ac','cross_ac']])
    stats(summary[['tr16','tr32','tr64','tr128','tr256','tr512','ds16','ds32','ds64','ds128','ds256','window']])
    stats(c[c.t_end>=32].pivot_table(index=['group','probe'],columns='t_end',values='ds'))
    for mode,tab in [('graph',g),('metric',m)]:
        print(mode,'largest supported individual slope >= 16',tab[['supported'+str(k) for k in [16,32,64,128,256]]].max().to_dict())
        print('windows',tab.window.sum(),'transverse time content',tab.cross_time.max())
    print('total candidates',g['empty'].sum(),'separating',g.neck.sum(),'largest fraction',g.maxside.max(),'minimal slices',g.five.sum())
    for l in ['1','2']:
        q=g[g.name.isin(['16k-'+l,'32k-'+l])].groupby('group').mean(numeric_only=True)
        rate=np.log(q.loc['32k']/q.loc['16k'])
        print(l,'scaling', (rate['n']/rate[['r1','r5','r10','r25','r50']]).round(3).to_dict())
