from segment import *
sys.path.insert(0,str(OLD))
from full_check import simplex
from analyze import verify
def verify_weight(root,a,sw,r):
    fn=root+f'_{sw}';info=verify(fn)
    V=0;area={};angle=defaultdict(list)
    for line in Path(fn+'.txt').read_text().splitlines():
        q=list(map(int,line.split()))
        v,t=simplex(tuple(abs(s) for s in q[5:]),a)
        V+=v
        for tri,y,g in t:
            h=tuple(sorted(q[x] for x in tri))
            assert abs(area.setdefault(h,y)-y)<1.e-10
            angle[h].append(g)
    lam=.8+math.log(2)*(2-5*math.acos(.25)/math.pi)
    weight=math.log(2)*math.fsum(area[h]*(1-math.fsum(g)/(2*math.pi)) for h,g in angle.items())-lam*V-.0005*(V-1024)**2
    geom=list(csv.reader(open(root+'.geom')))[sw//10]
    err=max(abs(weight-float(geom[2])),abs(V-float(geom[1])),abs(V-r['volume']))
    assert err<1.e-7
    return dict(**info,alpha=a,weight=weight,maxerror=err)
if __name__=='__main__':
    allrows=[];paths=[];report=[];checks=[]
    for i,a in enumerate((.8,1.,1.2)):
        pair=[f'a{i}_{s}' for s in ['thin','spread']]
        traces={p:list(csv.DictReader(open(p+'.csv'))) for p in pair}
        stop=min(int(t[-1]['sweep']) for t in traces.values())//200*200
        for root in pair:
            u=traces[root];end=int(u[-1]['sweep'])
            ticks=sorted(set(range(0,end,200))|{end})
            stages=[]
            for m in ticks:
                p=Path(f'{root}_{m}.txt')
                r=measure(p,round(10*a),'scan')
                assert int(u[m//10]['N0'])==r['N0'] and int(u[m//10]['N4'])==r['N4']
                r.update(sweep=m,run=root,mismatch=float(u[m//10]['noninteger']),time=0. if m==0 else float(Path(root+'.times').read_text().splitlines()[m//10-1].split(',')[1]))
                stages.append(r);paths.append(p);allrows.append(r)
            final=stages[-1]
            late=[r for r in stages if r['sweep']>end/2]
            record={k:v for k,v in final.items() if k!='sizes'}
            record['match_tick']=stop;record['match_share']=next(row['share'] for row in stages if row['sweep']==stop)
            for k in ['necks','share','vol_share','N0','N4','mismatch']:
                record['late_'+k]=sum(x[k] for x in late)/len(late)
            record['late_checks']=len(late)
            record['late_passes']=sum(x['share']>=.5 for x in late)
            for q in range(1,4):
                z=min(stages,key=lambda x:abs(x['time']-15*q))
                record['q'+str(q)]=z['share']
            print(root,final['N4'],final['N0'],final['necks'],*[round(record[k],4) for k in ['share','vol_share','match_share','late_share','mismatch']],flush=True)
            report.append(record)
            checks.append(verify_weight(root,a,end,final))
    claude(paths,allrows,'seg_run.txt')
    save('scan_all.csv',allrows);save('scan_report.csv',report);save('checked.csv',checks)
    print('matched checkpoints',len(allrows),'max error',max(r['maxerror'] for r in checks))
