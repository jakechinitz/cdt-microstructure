"""Ordinary 16k pair. Never reads the superseded pilot k4."""
from clearance import *
from calibrate16 import cp,log,STEPS,TARGET
from concurrent.futures import ThreadPoolExecutor
import msvcrt,os,psutil,shutil,time
DEST=src.parent/'ordinary5_Fresh16k01'
SEEDS=[43016171,43016399]
PROD=200000
MAXCAL=80000
PROTOCOL=base/'PROTOCOL_16K_V2.md'
def compare(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    diff=float(b.mean()-a.mean())
    se=float(np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b)))
    rel=abs(diff)/float((a.mean()+b.mean())/2)
    return dict(delta=diff,se=se,relative=rel,ok=abs(diff)<=2.5*se+1.e-14 and rel<=.01)
def report(data,k,end,prev):
    z=np.asarray(data,float)
    check(z.shape==(5000,2,2) and np.isfinite(z).all() and z.min()>0,'missing data')
    offsets=(z[:,:,0].mean(0)-TARGET).tolist()
    batch=(z[:,:,1]/z[:,:,0]).T.reshape(2,10,500).mean(2).tolist()
    inner=[compare(v[:5],v[5:]) for v in batch]
    ok=bool(max(map(abs,offsets))<=1)
    here=bool(ok and all(a['ok'] for a in inner))
    linked=prev is not None and prev['k4']==k and prev['end']==end-5000
    between=[compare(u,v) for u,v in zip(prev['batch'],batch)] if linked else []
    ready=bool(linked and prev['here'] and here and all(a['ok'] for a in between))
    return dict(end=end,k4=k,offsets=offsets,volume_ok=ok,batch=batch,inner=inner,between=between,here=here,ready=ready)
def adjustment(k,off,cap):
    return float(k+np.clip(cap*np.mean(off),-cap,cap))
def decision(k,end,r):
    check(end>=15000 and end%5000==0 and r['end']==end and r['k4']==k,'schedule')
    if end>=20000 and r['ready']:return 'freeze',k
    if end>=MAXCAL:return 'hold',k
    if not r['volume_ok']:return 'adjust',adjustment(k,r['offsets'],.001)
    return 'wait',k
def run4(x,k,seed,rng):
    series=[];stats=np.zeros((7,3),dtype=np.int64)
    for _ in range(4):
        rng,s=x['g'].step(cp(k),STEPS,seed,rng)
        stats+=s
        h=x['g'].counts()
        check(h[0]==40 and h[5]+h[6]==h[4] and abs(h[5]-TARGET)<640,'volume or counts')
        series.append([int(h[5]),int(h[6])])
    x['m']=x['g'].info()
    x['q']=d.score(x['m'])
    return rng,series,stats.tolist()
def setup():
    check(__debug__ and not (base/'STOP').exists(),'stop or unsafe')
    d.safety()
    check(shutil.disk_usage(src).free>8*1024**3,'disk')
    check(cp(d.CP[2])==(3.4215623928143537,0.5849849021308499,1.0201344462762552,.001,16000.) and STEPS==28160,'physics')
    mm=read(base/'meshes.json')
    check(read(base/'clearance.json')['ok'] and [a['seed'] for a in mm]==[16171,16399],'starts')
    X=[]
    for i,a in enumerate(mm):
        path=base/a['file']
        check(d.sha(path)==a['sha256'],'start hash')
        g=d.load_start(path);g.audit();m=g.info()
        check(m['V']==[400]*40 and m['N4']==STEPS,'wrong start')
        X.append(dict(id=i,g=g,m=m,q=d.score(m)))
    return mm,X
def check_slots():
    n=0
    for p in psutil.process_iter(['name','pid']):
        if p.pid==os.getpid() or not (p.info['name'] or '').lower().startswith('python'):continue
        try:args=[Path(t).name for t in p.cmdline()]
        except (psutil.NoSuchProcess,psutil.AccessDenied):continue
        if 'ordinary200k.py' in args:n+=2
        check(not set(args).intersection({'paired_50k.py','driver.py','calibrate16.py','pair16_v2.py'}),'other run')
    check(n<=2,'slot cap')
def save(f,r):
    f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n');f.flush()
def main():
    mm,X=setup();check_slots()
    gen=np.random.default_rng(161716399)
    k=d.CP[2];streams=['','']
    design=dict(starts=mm,seeds=SEEDS,cp_initial=cp(k),signature=d.signature(),lams=[0.,0.],attempts_per_sweep=STEPS,
                measured=PROD,max_discard=MAXCAL,files={p.name:d.sha(p) for p in (PROTOCOL,Path(__file__),base/'calibrate16.py',base/'clearance.py',base/'meshes.json')})
    DEST.mkdir()
    d.write(DEST/'design.json',design)
    log('start',DEST,SEEDS,cp(k))
    with ThreadPoolExecutor(2) as pool,(DEST/'gates.jsonl').open('x') as gates:
        for label,limit in [('discard',MAXCAL),('measurement',PROD)]:
            warm=label=='discard'
            if not warm:
                freeze=read(DEST/'common_frozen.json')
                check(freeze['cp']==list(cp(k)) and freeze['last']['ready'] and freeze['last']['end']>=20000,'locked')
                d.safety();check_slots()
            folder=DEST/label;folder.mkdir()
            d.checkpoint(folder,0,X,streams,gen)
            tick=time.monotonic();prev=None;buf=[]
            with (folder/'profiles.jsonl').open('x') as out:
                for end in range(4,limit+1,4):
                    jobs=[pool.submit(run4,x,k,SEEDS[i],streams[i]) for i,x in enumerate(X)]
                    results=[v.result() for v in jobs]
                    streams=[r[0] for r in results]
                    series=[list(t) for t in zip(*[r[1] for r in results])]
                    buf.extend(series)
                    save(out,dict(sweeps=end,k4=k,counts=series,slots=[d.state(x) for x in X],stats=[r[2] for r in results]))
                    if end%100==0:
                        if (base/'STOP').exists() or (DEST/'STOP').exists():
                            d.checkpoint(folder,end,X,streams,gen);log('held',label,end);return
                        if end%1000==0:d.checkpoint(folder,end,X,streams,gen)
                        if end==100 or end%500==0:log(label,end,'k4',k,'seconds',round(time.monotonic()-tick,2))
                    if warm and end<=10000:
                        if end%1000:continue
                        offset=(np.mean(np.array(buf)[:,:,0],axis=0)-TARGET).tolist();buf=[]
                        new=adjustment(k,offset,.0005) if end>5000 else k
                        save(gates,dict(phase='initial',end=end,k4=k,offsets=offset,next_k4=new))
                        k=new;continue
                    if end%5000:continue
                    r=report(buf,k,end,prev);buf=[]
                    action,new=decision(k,end,r) if warm else ('monitor',k)
                    save(gates,dict(phase=label,action=action,next_k4=new,**r))
                    log(label,end,action,'offsets',r['offsets'],'within',r['here'],'pair',r['ready'])
                    if action=='hold':
                        d.write(DEST/'HELD.json',r);return
                    if action=='freeze':
                        check(design['signature']==d.signature() and all(d.sha(base/f)==h for f,h in design['files'].items()),'files changed')
                        d.write(DEST/'common_frozen.json',dict(cp=cp(k),previous=prev,last=r,gate_digest=d.sha(DEST/'gates.jsonl')))
                        log('frozen',k,'discarded',end);break
                    prev=None if action=='adjust' else r
                    k=new
    d.write(DEST/'complete.json',dict(cp=cp(k),end=PROD,gates=d.sha(DEST/'gates.jsonl')))
    log('complete')
if __name__=='__main__':
    if sys.argv[1:]==['--start']:
        worker=psutil.Process()
        worker.nice(psutil.IDLE_PRIORITY_CLASS)
        check(worker.nice()==psutil.IDLE_PRIORITY_CLASS,'priority')
        with (base/'pair_v2.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            main()
    else:print('Needs --start')
