"""Read-only on archived runs. Writes only in this analysis directory."""
from pathlib import Path
import os,sys,json,hashlib,csv,psutil
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']: os.environ[k]='1'
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import numpy as np
from scipy.stats import rankdata
D=Path(__file__).resolve().parent
P=Path('C:/cdt_phase_test')
def read(f):return json.loads(f.read_bytes())
def write(name,rs):
    with (D/name).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rs[0].keys())
        w.writeheader()
        w.writerows(rs)
def rho(x,y):return np.corrcoef(rankdata(x),rankdata(y))[0,1]
def diag(x):
    z=np.asarray(x)
    ix=np.flatnonzero(z==z.max())
    a=ix[0]
    d=(abs(z[ix]-z[ix-1])+abs(z[ix]-z[(ix+1)%len(z)]))/2
    return int(a),float(d[0]),float(d.mean()),len(ix)
assert diag([80,40,50,60])==(0,30,30,1)
assert diag([30,30,30,30])==(0,0,0,4)
assert diag([70,40]*4)==(0,30,30,4)
assert diag([20,80,40,80,50])==(1,50,42.5,2)
windows=[];frames=[];checks=[]
def series(name,rows,n,delta):
    a=[]
    for r in rows:
        o=r['O'];j,raw,alt,nt=diag(o);v=r['N41']
        assert min(o)>0 and abs(v/n-1)<.04
        match=None if 'OP2' not in r else int(r['OP2']==raw)
        f=dict(path=name,sweep=r['since'],target=n,delta=delta,N41=v,center=j,previous=o[j-1],peak=o[j],following=o[(j+1)%len(o)],ties=nt,OP2=raw,pct=100*raw/v,tied_pct=100*alt/v,archive_match=match)
        a.append(f);frames.append(f)
    return a
def calc(a,lo,hi,m,tag):
    part=[r for r in a if lo<r['sweep']<=hi]
    step=2500 if part[0]['archive_match'] is not None else 200
    assert [r['sweep'] for r in part]==list(range(lo+step,hi+1,step))
    z=part[0]; x=np.array([r['pct'] for r in part])
    level=m.get('level','').lower()
    if not level:
        level='unresolved' if 'L' not in m else 'low' if m['L']<=.135 and not m['veto'] else 'high' if m['L']>=.165 and m['p']<=.1 else 'between'
    def avg(k):return np.mean([r[k] for r in part])
    inside=None
    if 'at' in m:
        K=80 if step==2500 else 40
        assert (m['last']-m['at'])%K==7
        inside=np.mean([(r['center']-m['at'])%K<8 for r in part])
    batches=x.reshape(4,-1).mean(1)
    windows.append(dict(path=z['path'],tag=tag,target=z['target'],delta=z['delta'],start_exclusive=lo,end=hi,count=len(x),L=m.get('L'),level=level,OP2=avg('OP2'),pct=x.mean(),tie_avg=avg('tied_pct'),p10=np.quantile(x,.1),median=np.median(x),p90=np.quantile(x,.9),lag1=np.corrcoef(x[:-1],x[1:])[0,1],batch1=batches[0],batch2=batches[1],batch3=batches[2],batch4=batches[3],inside=inside))
def archive():
    for name,d in read(D.parent/'H1-H4 archive reassessment/readings.json')['runs'].items():
        m=d.get('last') or d['windows'][-1]
        lo,hi=int(m['start']),int(m['stop'])
        path=P/'large_volume_2026-12-08/runs'/name
        s=int((path/'start_sweep.txt').read_text())
        with (path/'op2_log.jsonl').open() as f:
            r=[dict(x,since=x['sweep']-s) for x in map(json.loads,f) if lo<x['sweep']-s<=hi and (x['sweep']-s)%2500==0]
        a=series(name,r,d['couplings']['target_N41'],d['couplings']['Delta'])
        calc(a,lo,hi,m,'main')
def modern(prefix,n,names):
    branch=prefix=='Opposite32k'
    path=P/('ordinary3_'+prefix+'01')
    folder=path/('paths' if branch else 'measurement')
    results=read(path/'results.json') if branch else read(next(path.glob('score_*/results.json')))['branches']
    records=[[] for _ in names]
    h=hashlib.sha256()
    with (folder/'profiles.jsonl').open('rb') as f:
        for i,line in enumerate(f,1):
            h.update(line)
            if i%50 or (not branch and i<=25000): continue
            obj=json.loads(line);t=obj['sweeps'];assert t==4*i
            for k,x in enumerate(obj['slots']):
                assert x['id']==k and sum(x['V'])==x['N41']
                records[k].append(dict(x,since=t))
    assert i==50000 and h.hexdigest()==read((path if branch else folder)/'complete.json')['profiles']
    cp=folder/'block_00200000'
    for k,name in enumerate(names):
        q=read(cp/'verified.json')['items'][k]; p=cp/q['file']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==q['sha256']
        with np.load(p,allow_pickle=False) as f:
            times=f['v'][:,1];ind=f['p'][:,1:6]
        x=records[k][-1]
        assert ind.shape==(x['N4'],5)
        mx=np.zeros(len(x['O']),dtype=int)
        np.maximum.at(mx,times,np.bincount(ind.ravel(),minlength=len(times)))
        assert mx.tolist()==q['state']['O']==x['O']
        checks.append(dict(path=name,sha=q['sha256'],N4=len(ind),recounted_layers=len(mx)))
        a=series(name,records[k],n,.326138328034)
        if branch:
            u=results[name]
            for j,m in enumerate(u['halves']):calc(a,100000*j,100000*(j+1),m,'main' if j else 'early')
            for j,m in enumerate(u['blocks']):calc(a,20000*j,20000*(j+1),m,'block')
        else:calc(a,100000,200000,results['web'+str(k+1)]['shape']['stutter'],'main')
archive()
modern('Fresh16k',16000,['Flat1','Flat2'])
modern('Grown32k',32000,['Parent1','Parent2'])
forks=['LowA','LowB','HighA','HighB']
modern('Opposite32k',32000,forks)
print('Total',len(frames),'archive mismatches',sum(r['archive_match']==0 for r in frames),'ties',sum(r['ties']>1 for r in frames))
for r in windows:
    if r['tag']!='block' or r['path']=='LowB':
        print(r['path'],r['tag'],r['end'],r['level'],round(r['L'],3) if r['L']!=None else '-',*(round(r[k],3) if r[k]!=None else '-' for k in ('OP2','pct','lag1','batch1','batch2','batch3','batch4','inside')))
for name in forks+['pool']:
    u=[r for r in windows if r['tag']=='block' and name in (r['path'],'pool') and r['L']!=None]
    print(name,'rho',rho([r['L'] for r in u],[r['pct'] for r in u]))
write('windows.csv',windows);write('frames.csv',frames);write('recounts.csv',checks)
