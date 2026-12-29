from slab import *
import ast
def read(x):
    with open(x+'.csv') as f:return list(csv.DictReader(f))
R=list(twoto4(local))
d={tuple(sorted((local-((local-p)|(local-q)))|(p-local)|(q-local))) for p,q in C(R,2) if not ((local-p)&(local-q)) and (E(p)-old)!=(E(q)-old)}
rows=read('slab_count')
assert len(R)==15 and len(d)==83 and d<={ast.literal_eval(r['slab']) for r in rows}
assert Counter((r['factor'],r['added'],r['lost']) for r in rows)=={('4','1','0'):2,('1','0','0'):121}
assert sum(int(r['ways']) for r in rows if r['kind']=='two_flips')==204
assert len({r['slab'] for r in rows})==123
a=read('conditional')
assert Counter((r['yes'],r['no']) for r in a)=={('1','1'):119,('1','0'):66}
for r in a:
    if r['no']=='1':
        freq=ast.literal_eval(r['local_distribution'])
        assert max(freq)-min(freq)==1 and set(freq.values())=={1}
print('Binary pairs on',sum(int(r['initial']) for r in a if r['no']=='1'))
assert len(read('saved'))==34 and len(read('scan_all'))==156
for r,s in zip(read('scan_report'),read('disjoint')):
    assert r['web']==s['stem']
    assert (float(r['share'])>=.5)==(float(r['vol_share'])>=.5)==(int(s['alt_ge_half'])==200)
    assert int(s['alt_ge_half']) in (0,200)
print('Checks passed')
