import sys,csv
from collections import defaultdict
from pathlib import Path
import numpy as np
sys.path[:0]=['../Fragmentation','../Corrected universe screen']
from segment import save
from stats import rhat
fields=['largest','necks','anylargest','N4','N0','share','distance','noninteger','shells','density']
def load():
    z=defaultdict(list)
    for i in range(3):
        for r in csv.DictReader(open(f'data{i}.csv')):
            z[r['run']].append({k:float(v) for k,v in r.items() if k!='run'})
    assert len(z)==12 and all(len(x)==300 for x in z.values())
    return z
def summary(z):
    ans=[]
    for run,x in z.items():
        d=dict(run=run)
        for s,y in [('end',x[-1:]),('early',x[:150]),('q3',x[150:225]),('q4',x[225:]),('late',x[150:]),('exact',[v for v in x[150:] if v['N4']==1024])]:
            d[s+'_n']=len(y)
            d[s+'_above']=sum(v['largest']>=.5 for v in y)
            for k in fields:d[s+'_'+k]=np.mean([v[k] for v in y]) if y else ''
        ans.append(d)
        print(run,*[round(d[k],3) if d[k]!='' else '-' for k in 'end_largest late_largest late_above late_necks late_anylargest late_N0 late_share late_distance late_noninteger exact_n exact_largest'.split()])
    save('summary.csv',ans)
    return ans
def compare(z):
    ans=[];strata=[]
    for run,x in z.items():
        if not run.endswith('_off'):continue
        a=run[:-4]
        p,q=[z[a+'_'+t][150:] for t in ['off','on']]
        row=dict(pair=a)
        vols=sorted({v['N4'] for v in p}&{v['N4'] for v in q})
        grouped=[]
        for n in vols:
            groups=[[v for v in g if v['N4']==n] for g in [p,q]]
            w=min(map(len,groups))
            d=dict(pair=a,n=n,weight=w,off=len(groups[0]),on=len(groups[1]))
            for s,g in zip(['off','on'],groups):
                for k in fields:d[s+'_'+k]=np.mean([v[k] for v in g])
            strata.append(d);grouped.append(d)
        row['overlap']=sum(d['weight'] for d in grouped)
        for s in ['off','on']:
            for k in fields:row[s+'_'+k]=sum(d['weight']*d[s+'_'+k] for d in grouped)/row['overlap'] if grouped else ''
        ans.append(row)
        print(a,*[round(row[k],3) if row[k]!='' else '-' for k in 'overlap off_largest on_largest off_N0 on_N0'.split()])
    save('matched.csv',ans);save('strata.csv',strata)
    for arm in ['off','on']:
        q=[r for r in strata if not r['pair'].startswith('r0') and r['n']==1024]
        print('exact 1024',arm,sum(r[arm] for r in q),np.average([r[arm+'_largest'] for r in q],weights=[r[arm] for r in q]))
def mixing(z):
    a=[]
    for s in ['off','on']:
        chains=[x[150:] for r,x in z.items() if r.endswith(s) and not r.startswith('r0')]
        row=dict(arm=s)
        for k in fields:
            y=np.array([[v[k] for v in x] for x in chains])
            row[k]=rhat(y)
        a.append(row)
        print('Rhat',s,*[round(row[k],3) for k in fields])
    save('mixing.csv',a)
if __name__=='__main__':
    z=load();summary(z);compare(z);mixing(z)
