"""Consolidate the saved read-only instrument checks."""
from pathlib import Path
import json, csv, statistics as stats
from io import StringIO
here=Path(__file__).resolve().parent
def get(name):
    return json.loads((here/name).read_bytes())
def med(data,key):
    return stats.median(x[key] for x in data)
f=StringIO()
w=csv.writer(f,lineterminator='\n')
w.writerow('parent sweeps peak fold_median core_fold_median frame_passes centers one_rank5 one_pass sample_size sampled_one_pass two_rank5 two_pass'.split())
cores=get('core.json')
a=get('curvature.json')
b=get('two.json')
assert len(a)==len(b)==8 and len(cores)==24
for x,y in zip(a,b):
    p=x['parent'];s=x['sweep'];name=f'{p}_{s}'
    u=get('transfer_'+name+'.json')
    t=[get('slice_'+name+f'_{i}.json') for i in range(3)]
    c=[h for h in cores if h['parent']==p and h['sweep']==s]
    assert len(c)==3 and len(set(h['source'] for h in [*c,*t,u,x,y]))==1
    assert not u['triplet'] and not any(h['chart_ok'] for h in c+t)
    v=x['all']['star'];z=y['samples']
    w.writerow([p,s,u['layers'][1],med(t,'inverted'),med(c,'inverted'),sum(h['transport_ok'] for h in u['pairs']),v['n'],v['rank'][5],round(v['fraction']*v['n']),len(z),sum(h['rings'][1]['good'] for h in z),sum(h['rings'][2]['rank']==5 for h in z),sum(h['rings'][2]['good'] for h in z)])
print(f.getvalue())
data=f.getvalue().encode()
out=here/'results.csv'
if out.exists():assert out.read_bytes()==data
else:
    with out.open('xb') as fp:fp.write(data)
for k in ('all','1','2','3','4'):
    sub=[(x['all'] if k=='all' else x['bytype'][k]) for x in a]
    print(k,'n,zero,one rank and pass',sum(x['star']['n'] for x in sub),sum(x['single']['rank'][0] for x in sub),sum(x['star']['rank'][5] for x in sub),sum(round(x['star']['fraction']*x['star']['n']) for x in sub))
    for i in (1,2):
        rows=[s['rings'][i] for y in b for s in y['samples'] if k=='all' or str(s['k'])==k]
        ok=[r for r in rows if r['good']]
        print(i,len(rows),sum(r['rank']==5 for r in rows),len(ok),max(r['err'] for r in ok),med(ok,'condition'),med(ok,'rows'),1/med(ok,'smin'),1/min(r['smin'] for r in ok))
