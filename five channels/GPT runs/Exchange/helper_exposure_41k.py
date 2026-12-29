"""Frozen to checkpoint epoch 10500 (1k pilot + 41k measured). Read only."""
import numpy as np, json,sys
from paired_50k import first,folders,monitor,here,pilot,read
from exchange_math import w
def analyze():
    path=folders[0]
    rows=list(monitor.stream(pilot,0))
    assert len(rows)==first
    for r in monitor.stream(path,first):
        if r['epoch']>10500:break
        rows.append(r)
    assert len(rows)==10500
    before=[];after=[];ids=[0,1,2,3]
    for e,r in enumerate(rows):
        assert e+1==r['epoch']
        before.append(ids.copy())
        for a,b,i,j,l,ok in r['swaps']:
            assert [ids[a],ids[b]]==[i,j]
            if ok:ids[a],ids[b]=j,i
        after.append([x['id'] for x in r['slots']])
        assert ids==after[-1]
    before,after=map(np.asarray,(before,after))
    spans={'all':(0,10500),'measured':(250,10500),'first_12k':(250,3250),'next_12k':(3250,6250),'quoted_6k':(4750,6250),'last_17k':(6250,10500)}
    report={}
    for i,name,k in [(0,'fresh8171',27),(2,'fresh3299',55)]:
        q={}
        for label,(a,b) in spans.items():
            during=(before[a:b]==i).sum(axis=0)
            post=(after[a:b]==i).sum(axis=0)
            d={'updates':during.tolist(),'after_swap':post.tolist(),'plus16_pct':round(float(100*during[3]/(b-a)),2)}
            for select in ['walker','arrived_in_zero','updated_in_zero']:
                sample=[]
                for j in range(a,b):
                    if select=='arrived_in_zero' and after[j,2]!=i:continue
                    if select=='updated_in_zero' and before[j,2]!=i:continue
                    sample.append(rows[j]['slots'][list(after[j]).index(i)])
                o,v=[np.log([x[f][k:k+8] for x in sample]).mean(axis=0) for f in ('O','V')]
                ratio=lambda y:float(np.exp(y[::2].mean()-y[1::2].mean()))
                d[select]=dict(n=len(sample),order=np.rint(np.exp(o)).astype(int).tolist(),peak_contrast=float(o@w),volume_normalized_ratio=ratio(o-v))
            q[label]=d
            print(name,label,d['updates'],d['plus16_pct'],[round(d[s]['peak_contrast'],3) for s in ('walker','arrived_in_zero','updated_in_zero')],round(d['arrived_in_zero']['volume_normalized_ratio'],3))
        report[name]=q
    return report
if __name__=='__main__':
    r=analyze()
    assert r['fresh8171']['quoted_6k']['walker']['order']==[823,587,969,593,1095,739,923,666]
    with (here/'helper_exposure_41k.json').open('x') as f:json.dump(r,f,indent=2)
