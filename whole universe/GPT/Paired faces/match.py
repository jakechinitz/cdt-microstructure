from pathlib import Path
from collections import Counter
import csv
from statistics import mean
def z(path):
    return [r for r in csv.DictReader(open(path)) if int(r['sweep'])>3000]
o=z('../Counting control/data1.csv');n=z('paired_points.csv')
out=[]
for s in ['thin','spread']:
    for arm in ['on','off']:
        q=s+'_'+arm
        ref=[r for r in o if r['run']=='r1_'+q]
        pair=[r for r in n if r['run']=='paired_'+q]
        assert len(ref)==len(pair)==150
        count=Counter(r['N4'] for r in ref)&Counter(r['N4'] for r in pair)
        row={'pair':q,'overlap':sum(count.values())}
        for name,sample in [('before',ref),('after',pair)]:
            for k in ['largest','necks','N0','N4','share','distance','noninteger']:
                row[name+'_'+k]=sum(w*mean(float(r[k]) for r in sample if r['N4']==v) for v,w in count.items())/row['overlap']
            exact=[float(r['largest']) for r in sample if int(r['N4'])==1024]
            row[name+'_exact_n']=len(exact);row[name+'_exact']=mean(exact) if exact else ''
        assert row['before_N4']==row['after_N4']
        out.append(row)
with open('match.csv','x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
for r in out:print(r['pair'],r['overlap'],*[round(r[a+'_'+b],4) for b in ['largest','exact','N0','necks','distance'] for a in ['before','after']])
