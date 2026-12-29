"""Wait for the audited O50k01R1 endpoint. Only IDs 0 and 2 can continue."""
from paired_50k import d, here, first, stop, folders, log, check, read, verify_checkpoint, monitor
from concurrent.futures import ThreadPoolExecutor
import ctypes,sys,msvcrt,psutil,json,time,shutil,numpy as np
from pathlib import Path
src=folders[1].parent/'exchange5_O50k01R1'
dest=src.parent/'exchange5_Ofresh200k01'
watch_pid=66012
ids=(0,2)
names=('fresh8171.json','fresh3299.json')
end=first+50000
armed=here/'ordinary200k_armed.json'
def held():
    return any(p.exists() for p in (here/'HOLD_ordinary200k',here/'HOLD_paired_50k',src/'STOP',folders[1]/'STOP',dest/'STOP'))
def record():
    return dict(source=str(src),destination=str(dest),first=stop,last=end,watch=watch_pid,selected=ids,schedule='fixed_200k',measured_per_geometry=4*(end-first),
        code={p.name:d.sha(p) for p in (Path(__file__),here/'FRESH_200K_FIXED.md',here/'monitor.py',here/'paired_50k.py',src/'design.json')},
        engine=d.signature())
def preflight():
    d.safety()
    check(not held() and not dest.exists(),'hold or previous attempt')
    q=read(src/'design.json')
    check(q['signature']==d.signature() and q['first']==1200 and q['stop']==stop==12750 and end==50250,'source or length')
    check(q['lams']==[0.]*4 and q['cp']==list(d.CP) and q['attempts']==d.ATTEMPTS==450560,'ordinary settings')
    check(all(q[k]==read(folders[1]/'design.json')[k] for k in ('seeds','starts','signature','cp','lams','stop')),'resume mismatch')
    for i,n in zip(ids,names):
        check(q['starts'][i]['sha256']==read(here/'validation.json')['fresh'][n]['hash']==d.sha(here/n),'fresh ID mismatch')
    check(shutil.disk_usage(src).free>12*1024**3,'disk space')
    return q
def select(c):
    epoch,allx,streams,gen=d.restore(c)
    check([x['id'] for x in allx]==[0,1,2,3] and len(streams)==4,'checkpoint order')
    return epoch,[allx[i] for i in ids],[streams[i] for i in ids],gen
def block(pool,X,streams,gen,seeds,fn):
    # Use the original four slot uniforms, preserving the exact random streams.
    draws=gen.random(4)
    fs=[pool.submit(fn,x,0.,d.ATTEMPTS,seeds[j],streams[j],float(draws[i])) for j,(i,x) in enumerate(zip(ids,X))]
    moves=[]
    for j,f in enumerate(fs):
        streams[j],a=f.result()
        check(a['taken'] and a['log_ratio']==0,'bias detected')
        moves.append(a)
    return moves
def extend(q,source):
    d.safety()
    k,X,streams,gen=select(source)
    check(k==stop and not held(),'extension blocked')
    dest.mkdir()
    seeds=[q['seeds'][i] for i in ids]
    d.write(dest/'design.json',dict(starts=[q['starts'][i] for i in ids],walker_ids=ids,seeds=seeds,first=k,stop=end,
        warmup_epochs=first,lams=[0.,0.],signature=d.signature(),cp=d.CP,attempts=d.ATTEMPTS,source=str(source),schedule='fixed_200k'))
    d.checkpoint(dest,k,X,streams,gen)
    log('Start two ordinary fresh continuations',str(dest))
    with ThreadPoolExecutor(2) as pool,(dest/'exchange.jsonl').open('x') as out:
        for e in range(k+1,end+1):
            t=time.monotonic()
            moves=block(pool,X,streams,gen,seeds,d.advance)
            flag=held()
            if e%100==0 or flag or e==end:d.checkpoint(dest,e,X,streams,gen)
            r=dict(epoch=e,sweeps=4*(e-first),moves=moves,swaps=[],slots=[d.state(x) for x in X],seconds=time.monotonic()-t)
            out.write(json.dumps(r)+'\n');out.flush()
            if e%500==0:log('audited measured sweeps',r['sweeps'])
            if flag:break
    m=read(dest/f'block_{e:08d}'/'verified.json')
    check(m['epoch']==e and [i['state'] for i in m['items']]==r['slots'] and all(d.sha(dest/f'block_{e:08d}'/i['file'])==i['sha256'] for i in m['items']),'terminal checkpoint')
    d.write(dest/'end.json',dict(complete=e==end,epoch=e,measured=4*(e-first)))
    log('Stopped at measured sweeps',4*(e-first))
def wait_and_run():
    preflight()
    proc=psutil.Process(watch_pid)
    check('driver.py' in proc.cmdline() and src.name.removeprefix('exchange5_') in proc.cmdline(),'wrong worker')
    d.write(armed,record())
    log('Armed. Fresh IDs 0 and 2 to 200k with no concentration condition. Waiting for',watch_pid,src,'through epoch',stop)
    while proc.is_running():
        if held():log('Hold requested');return
        try:proc.wait(timeout=60)
        except psutil.TimeoutExpired:continue
        break
    if held():log('Hold requested');return
    q=preflight()
    check(read(armed)==json.loads(json.dumps(record())),'queue changed')
    c=src/f'block_{stop:08d}'
    m=verify_checkpoint(c,stop)
    check([t['state']['id'] for t in m['items']]==[0,1,2,3],'unexpected IDs')
    log('Verified 50k endpoint. Both fresh runs scheduled for 200k regardless of concentration.')
    with (here/'test_lanes.lock').open('a+b') as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        extend(q,c)
if __name__=='__main__':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    if sys.argv[1:]==['--arm']:wait_and_run()
    else:raise SystemExit('Use --arm to arm the fixed continuation')
