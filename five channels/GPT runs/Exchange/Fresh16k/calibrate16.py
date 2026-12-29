"""Volume-only pilot. Uses two low-priority lanes, never advances a measurement file."""
from clearance import *
import psutil,os,msvcrt,time
from concurrent.futures import ThreadPoolExecutor
TARGET=16000
STEPS=28160
SEEDS=[16827133,16912947]
def cp(k):
    return (d.CP[0],d.CP[1],float(k),d.CP[3],float(TARGET))
def segment(g,k,seed,stream):
    data=[]
    for i in range(40):
        stream,stats=g.step(cp(k),STEPS,seed,stream)
        h=g.counts()
        check(sum(h[5:])==h[4] and abs(h[5]-TARGET)<640,'pin excursion')
        data.append([int(h[5]),int(h[6]),int(h[3])])
    return stream,data
def log(*args):print(time.strftime('%H:%M:%S'),*args,flush=True)
def main():
    check(__debug__,'checks required')
    d.safety()
    m=read(base/'meshes.json')
    check(len(m)==2 and read(base/'clearance.json')['ok'],'design')
    for p in psutil.process_iter(['pid','name']):
        if p.info['pid']!=os.getpid() and p.info['name'].lower().startswith('python'):
            try:args=p.cmdline()
            except (psutil.NoSuchProcess,psutil.AccessDenied):continue
            check(not any(Path(t).name in ('driver.py','calibrate16.py') for t in args),'other simulation')
    gs=[]
    for a in m:
        p=base/a['file']
        check(d.sha(p)==a['sha256'],'file changed')
        g=d.load_start(p);g.audit()
        check(g.info()['N4']==STEPS and g.info()['N41']==TARGET,'geometry counts')
        gs.append(g)
    d.write(base/'calibration_design.json',dict(initial_cp=cp(d.CP[2]),engine=d.signature(),pilot_seeds=SEEDS,hashes={f:d.sha(base/f) for f in ['calibrate16.py','PLAN.md','meshes.json','clearance.json']},attempts=STEPS,discard=800,collect=1600,validate=800))
    stream=['',''];k=[d.CP[2]]*2;cal=[];hold=[]
    with ThreadPoolExecutor(max_workers=2) as pool,(base/'blocks.jsonl').open('x') as out:
        for n in range(1,81):
            check(not (base/'STOP').exists(),'stop requested')
            if n==61:
                frozen=float(np.mean(cal))
                k=[frozen]*2
                d.write(base/'frozen_candidate.json',dict(k4=frozen,cp=cp(frozen),applied_means=np.mean(cal,axis=0).tolist()))
                log('frozen before holdout',frozen)
            f=[pool.submit(segment,gs[i],k[i],SEEDS[i],stream[i]) for i in range(2)]
            results=[v.result() for v in f]
            stream=[a[0] for a in results]
            data=np.array([a[1] for a in results])
            residual=data[:,20:,0].mean(axis=1)-TARGET
            if 21<=n<=60:cal.append(k.copy())
            if n>=61:hold.append(data)
            if n%10==0:
                for g in gs:g.audit()
            out.write(json.dumps(dict(end=n*40,applied=k,observations=data.tolist(),audit=n%10==0))+'\n');out.flush()
            if n%5==0:log('endpoint',n*40,'k4',k,'N41,N32,N0',data.mean(axis=1).round(1).tolist())
            if n<=60:k=[float(x+d.CP[3]*v) for x,v in zip(k,residual)]
    h=np.concatenate(hold,axis=1)
    u=h[:,:,0].mean(axis=1)
    halves=h.reshape(2,2,400,3).mean(axis=2)
    valid=bool(max(abs(u-TARGET))<=40 and np.max(abs(halves[:,:,0]-TARGET))<=80)
    d.write(base/'calibration_result.json',dict(ok=valid,mean_k4_early_late=np.array(cal).reshape(2,20,2).mean(axis=1).tolist(),frozen_k4=frozen,cp=cp(frozen),holdout_halves_N41_N32_N0=halves.tolist(),holdout_N41=u.tolist(),holdout_sd=h[:,:,0].std(axis=1).tolist(),log_digest=d.sha(base/'blocks.jsonl')))
    log('volume validation',valid,u)
if __name__=='__main__':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    with (base/'calibration.lock').open('a+b') as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        main()
