from shape import *
from datetime import datetime
from pathlib import Path
from parallel import trial
folder=Path(__file__).resolve().parent
o=(0,0,0,8)
cases=[('empty',4,23,[]),('single',4,32,[o]),('unfinished',4,40,[o,(2,1,3,11)]),('adjacent',4,36,[o,(1,0,0,9)]),('same',4,36,[o,o]),('apart',4,39,[o,(2,2,0,8)]),('later',4,54,[o,(1,2,0,26)]),('triple',4,43,[o,(2,1,3,11),(1,0,1,10)]),('wider',5,48,[o,(2,1,3,11)])]
def run(name,n,T,spots):
    w=History(n,T,spots)
    r=check(w,4,T-5,True)
    t=w.ticks()
    r.update(name=name,n=n,T=T,spots=spots)
    r['source_time']=sorted(t[w.ids[x,zero]] for x in spots)
    r['tail']=dict(Counter(t[a]-t[v] for (v,i),a in w.arrows.items() if t[v]==T-5))
    r['delay']=dict(Counter(t[a]-t[v] for (v,i),a in w.arrows.items() if 4<=t[v]<=T-5))
    target=(n+len(spots))**3
    r['pass_basic']=bool(r['null'] and not r['folds'] and not r['boundary_inside'] and r['chart_min']>0 and abs(r['chart_total_error'])<1e-6 and set(r['out'])=={4} and r['final_pieces']==24*target and r['tail']=={1:4*target})
    r['full_score']=all(z['extent']==[None,None] or 4<z['extent'][0] and z['extent'][-1]<T-5 for z in r['scores'])
    return r
if __name__=='__main__':
    out=folder/('suite_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.jsonl')
    print(out,flush=True)
    with out.open('x') as f:
        for a in cases:
            r=run(*a)
            print(json.dumps(r),file=f,flush=True)
            print(r['name'],r['pieces'],r['pass_basic'],r['full_score'],r['profile'][-6:],[round(m['lnW'],6) for m in r['scores']],flush=True)
        for n in [0,1,2,3,4,6]:
            r=trial([(-max(2,n),2)]*3+[(-1,n+1)],{j:(0,0,0) for j in range(n)})
            print(json.dumps(r),file=f,flush=True)
            print('aligned',n,r['pieces'],r['first_retimed'],flush=True)
