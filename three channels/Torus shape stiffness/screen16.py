"""Deferred two-lane density-only screen. No simulation on import, prepare or status."""
from seed16 import *
import math,time,shutil,datetime
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import t as student
scratch=Path('C:/cdt_phase_test')
prior=scratch/'ordinary3_FastGrown64k01'
out=scratch/'ordinary3_TorusDensity16k01'
lock=here/'DENSITY16.lock.json'
ids=[316804231,316808997]
limits=np.array([[.1587766966,.1619843066],[1.2392475665,1.2898290998]])
def load(f):return json.loads(f.read_bytes())
def save(f,x):
    with f.open('x',encoding='utf8') as g:json.dump(x,g,indent=1,default=lambda a:a.tolist(),allow_nan=False)
def log(*a):print(datetime.datetime.now().astimezone().isoformat(timespec='seconds'),*a,flush=True)
def signature():
    paths=[here/x for x in ('seed16.py','STATIC.json','DENSITY16.md','screen16.py')]+[Path(fast.__file__),fast.dll,Path(fast.ref.__file__),fast.ref.dll,prior/'launch.json']
    return {str(f):sha(f) for f in paths}
def hold():return any((p/'STOP').exists() for p in (here,out,prior,here.parent/'Three channels grown 64k'))
def ready():
    if hold() or out.exists():return False
    p=load(prior/'launch.json')
    if psutil.pid_exists(p['pid']) or not (prior/'complete.json').exists():return False
    q=load(prior/'complete.json')
    if q['end']!=200000 or q['discard']!=632000:return False
    files=[f for f in prior.glob('score_*/REPORT.md') if f.stat().st_size and (f.parent/'results.json').exists()]
    if not files:return False
    return any(load(f.parent/'results.json')['plan']==p['lock'] for f in files)
def cp(k):return (2.20205311516,.326138328034,k,.001,16000.)
def replay(i):
    d=make(i);u=fast.ref.Geometry(d);v=fast.Fast(d);state=''
    for _ in range(2):
        a,r=u.step(cp(.925),28160,ids[i],state)
        b,s=v.step(cp(.925),28160,ids[i],state)
        assert a==b and np.array_equal(r,s) and all(np.array_equal(x,y) for x,y in zip(u.pack(),v.pack()))
        state=a;v=fast.Fast(v.pack())
    u.audit();v.audit()
def advance(g,k,seed,state):
    counts=np.empty((100,3),dtype=np.int64)
    for j in range(100):
        state,stats=g.step(cp(k),28160,seed,state)
        c=g.counts()
        assert c[0]==8 and c[4]==c[5]+c[6] and abs(c[5]-16000)<640 and stats.sum()==28160
        counts[j]=c[[3,5,6]]
    return state,counts
def checkpoint(end,G,states,k):
    d=out/f'block_{end:06d}';d.mkdir()
    hashes=[]
    for i,g in enumerate(G):
        g.audit();h,v,p=g.pack()
        f=d/f'{i}.npz'
        with f.open('xb') as stream:np.savez(stream,h=h,v=v,p=p)
        hashes.append(sha(f))
    save(d/'audit.json',dict(end=end,streams=states,k4=k,digests=hashes))
def inside(x):return bool(((x>=limits[:,0])&(x<=limits[:,1])).all())
def assess(a):
    assert a.shape==(40000,3) and np.all(abs(a[:,1]-16000)<640)
    r=a[:,[0,2]]/a[:,1:2]
    halves=r.reshape(2,-1,2).mean(1)
    m=r.mean(0);ci={};flags=[]
    for batch in [2000,4000]:
        y=r.reshape(-1,batch,2).mean(1)
        span=student.ppf(.975,len(y)-1)*y.std(0,ddof=1)/np.sqrt(len(y))
        ci[str(batch)]=[m-span,m+span]
        if not inside(m-span) or not inside(m+span):flags.append(f'interval {batch}')
        if batch==2000:
            se=y.reshape(2,10,2).std(1,ddof=1)/np.sqrt(10)
            if np.any(abs(halves[1]-halves[0])>3*np.linalg.norm(se,axis=0)):flags.append('drift')
    offset=float(a[:,1].mean()-16000)
    if abs(offset)>5:flags.append('volume')
    decision='MISS' if not inside(halves) else ('UNRESOLVED' if flags else 'PASS')
    return dict(mean=m,halves=halves,intervals=ci,offset=offset,flags=flags,decision=decision)
def go():
    assert ready() and shutil.disk_usage(scratch).free>10*2**30
    diag=load(here/'STATIC.json')
    assert [inspect(i) for i in range(2)]==diag
    for i in range(2):replay(i)
    assert ready() and signature()==load(lock)
    out.mkdir()
    save(out/'launch.json',dict(pid=os.getpid(),seeds=ids,lock=sha(lock),replay='exact'))
    k=.925;applied=[];states=['',''];start=time.monotonic()
    G=[fast.Fast(make(i)) for i in range(2)]
    a=np.empty((120000,2,3),dtype=np.int64)
    with ThreadPoolExecutor(2) as pool,(out/'counts.i8').open('xb') as stream,(out/'calibration.jsonl').open('x') as f:
        for end in range(100,120001,100):
            futures=[pool.submit(advance,g,k,ids[i],states[i]) for i,g in enumerate(G)]
            for i,fu in enumerate(futures):
                states[i],a[end-100:end,i]=fu.result()
            assert states[0]!=states[1] and all(len(s)==64 for s in states)
            stream.write(a[end-100:end].tobytes());stream.flush()
            if hold():
                checkpoint(end,G,states,k);log('User hold',end);return
            if end%1000:continue
            old=k;shift=a[end-1000:end,:,1].mean(0)-16000
            if end<=60000:
                if end>40000:applied.append(k)
                if end<60000:k=float(k+np.clip(.0005*shift.mean(),-.003,.003))
                else:
                    assert len(applied)==20
                    k=math.fsum(applied)/20
                    save(out/'frozen.json',dict(k=k,used=applied))
            print(json.dumps(dict(end=end,offset=shift.tolist(),used=old,next=k)),file=f,flush=True)
            if end%2000==0:checkpoint(end,G,states,k)
            log('settle' if end<=80000 else 'density',end,'seconds',round(time.monotonic()-start,2),'k4',k,'N41 offset',shift.tolist())
    check=np.fromfile(out/'counts.i8',dtype='i8').reshape(-1,2,3)
    assert np.array_equal(check,a) and signature()==load(lock) and k==load(out/'frozen.json')['k']
    rows=[assess(check[80000:,i]) for i in range(2)]
    result='MISS' if any(x['decision']=='MISS' for x in rows) else ('PASS' if all(x['decision']=='PASS' for x in rows) else 'UNRESOLVED')
    save(out/'results.json',dict(densities=rows,screen=result,counts=sha(out/'counts.i8'),end=end))
    log('Final density screen',result)
def testlogic():
    a=np.tile([2566,16000,20233],(40000,1))
    assert assess(a)['decision']=='PASS'
    b=a.copy();b[:,0]=2000
    assert assess(b)['decision']=='MISS'
    b=a.copy();b[:20000,0]+=4
    assert assess(b)['decision']=='UNRESOLVED'
    b=a.copy();b[:,1]+=10
    assert assess(b)['decision']=='UNRESOLVED'
if __name__=='__main__':
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    if not __debug__:raise RuntimeError('Use standard Python')
    action=sys.argv[1:]
    if action==['prepare']:
        testlogic()
        assert not out.exists() and load(here/'STATIC.json')==[inspect(i) for i in range(2)]
        save(lock,signature())
    assert signature()==load(lock)
    if action==['run']:go()
    elif action in (['prepare'],['status']):log('Lock',sha(lock),'ready',ready(),'hold',hold(),'allocated',out.exists())
    else:raise SystemExit('Use prepare, status or run')
