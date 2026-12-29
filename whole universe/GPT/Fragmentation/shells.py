from sensitivity import graph_parts
from conditional import *
rows=list(csv.DictReader(open('conditional.csv')))
out=[]
for r in csv.DictReader(open('scan_all.csv')):
    K,W,L,sp=mesh(Path(r['web']+'.txt'))
    shells=sorted(set(allshell(W))-set(K))
    sizes=graph_parts(K,W,shells)
    assert sizes[0]<=int(r['max_size'])
    c=[q for q in rows if q['stem']==r['web']]
    rec=dict(web=r['web'],N4=len(K),N0=r['N0'],spatial=r['necks'],all_shells=len(shells),largest_any=sizes[0]/len(K),forced_count='',forced_share='')
    if c:
        forced=[tuple(map(int,q['shell'].split())) for q in c if q['no']=='0']
        rec.update(forced_count=len(forced),forced_share=graph_parts(K,W,forced)[0]/len(K))
    out.append(rec)
save('shells.csv',out)
