"""Exchange sampler. Explicit start only, no automatic handoff from the live set."""
from settings import *
from geometry import Geometry,arrays,home,sha,dll
from exchange_math import *
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json,ctypes,subprocess,time,msvcrt,hashlib
archive=Path('C:/cdt_phase_test/r5_200k_2026-12-27')
def signature():
    return {f:sha(home/f) for f in ['driver.py','exchange_math.py','geometry.py','settings.py',dll.name]}
def load_start(p):
    if p.suffix=='.json':return Geometry(arrays(p))
    with np.load(p,allow_pickle=False) as f:return Geometry([f[k] for k in ['h','v','p']])
def advance(x,lam,n,seed,rng,u,cp=CP):
    g=x['g']
    if lam:g.backup()
    rng,stats=g.step(cp,n,seed,rng)
    new=g.info();q=score(new)
    lr=block_ratio(lam,x['q'],q)
    ok=accept(lr,u)
    if ok:x.update(q=q,m=new)
    else:
        g.restore()
        if g.info()!=x['m']:raise RuntimeError('restore error')
    return rng,dict(taken=ok,log_ratio=lr,candidate=q,stats=stats.tolist())
def exchange(X,lams,epoch,gen):
    swaps=[]
    for i,j in bonds(epoch,len(X)):
        a,b=X[i],X[j]
        lr=swap_ratio(lams[i],lams[j],a['q'],b['q'])
        ok=accept(lr,gen.random())
        if ok:X[i],X[j]=b,a
        swaps.append([i,j,a['id'],b['id'],lr,ok])
    return swaps
def init(p,i):
    g=load_start(p);g.audit();m=g.info()
    if len(m['O'])!=80:raise ValueError('wrong period')
    return dict(id=i,g=g,m=m,q=score(m))
def state(x):return dict(id=x['id'],q=x['q'],**x['m'])
def write(p,d):
    with p.open('x') as f:json.dump(d,f,indent=1)
def checkpoint(folder,k,X,streams,gen):
    d=folder/('block_%08d'%k)
    d.mkdir()
    items=[]
    for i,x in enumerate(X):
        g=x['g'];g.audit()
        h,v,p=g.pack()
        dest=d/f'{i}.npz'
        with dest.open('xb') as f:np.savez(f,h=h,v=v,p=p)
        items.append(dict(file=dest.name,sha256=sha(dest),state=state(x)))
    write(d/'verified.json',dict(epoch=k,items=items,streams=streams,random=gen.bit_generator.state,signature=signature()))
    return d
def restore(d):
    data=json.loads((d/'verified.json').read_text())
    if data['signature']!=signature():raise ValueError('build changed')
    X=[]
    for item in data['items']:
        p=d/item['file']
        if sha(p)!=item['sha256']:raise ValueError('checkpoint hash')
        x=init(p,item['state']['id'])
        if state(x)!=item['state']:raise ValueError('changed state')
        X.append(x)
    gen=np.random.default_rng();gen.bit_generator.state=data['random']
    return data['epoch'],X,data['streams'],gen
def safety():
    # This build reserves all four lanes for one exchange ensemble.
    import psutil
    conflicts=[p.pid for p in psutil.process_iter(['name']) if (p.info['name'] or '').lower() in ('cdt4z.exe','cdt4.exe')]
    if conflicts:raise RuntimeError('H workers still running. No exchange started: '+str(conflicts))
    if not (home/'validation.json').exists():raise RuntimeError('check validation')
    verified=json.loads((home/'validation.json').read_text())
    if verified['signature']!=signature() or not verified['ok']:raise RuntimeError('unverified build')
def run(name,stop,source=None,control=False):
    safety()
    if not name.isalnum() or stop<1:raise ValueError('invalid run specification')
    folder=archive.parent/('exchange5_'+name)
    if source:
        parent=json.loads((source.parent/'design.json').read_text())
        lams=tuple(parent['lams'])
        if parent['signature']!=signature():raise ValueError('resume signature mismatch')
        epoch,X,streams,gen=restore(source)
        starts=parent['starts'];seeds=parent['seeds']
    else:
        lams=(0.,)*4 if control else LAM
        paths=[home/'fresh8171.json',archive/'C40/pilot.json',home/'fresh3299.json',archive/'C15/pilot.json']
        starts=[dict(path=str(p),sha256=sha(p)) for p in paths]
        if starts[1]['sha256']!='a1ccaaa15763a2f5d0a5435b763c5bcdfc3928fbe950d2f220679be5dd59d96d' or starts[3]['sha256']!='21d44736189ef907ca958346ec241e8e9c252f67094dcf8c3260541a7645696c':raise ValueError('pilot hash')
        for i in (0,2):
            if starts[i]['sha256']!=json.loads((home/'validation.json').read_text())['fresh'][paths[i].name]['hash']:raise ValueError('seed changed')
        epoch=0;streams=['']*4;gen=np.random.default_rng(645721 if control else 941753)
        seeds=[int(s) for s in gen.integers(1,2**60,4)]
        X=[init(p,i) for i,p in enumerate(paths)]
    if stop<=epoch:raise ValueError('end must exceed checkpoint')
    folder.mkdir()
    write(folder/'design.json',dict(starts=starts,seeds=seeds,signature=signature(),lams=lams,cp=CP,attempts=ATTEMPTS,
            first=epoch,stop=stop,source=str(source),target=TARGET))
    checkpoint(folder,epoch,X,streams,gen)
    with ThreadPoolExecutor(4) as pool,(folder/'exchange.jsonl').open('x') as log:
        for k in range(epoch,stop):
            tic=time.monotonic()
            fs=[pool.submit(advance,x,lams[i],ATTEMPTS,seeds[i],streams[i],gen.random()) for i,x in enumerate(X)]
            moves=[]
            for i,f in enumerate(fs):streams[i],a=f.result();moves.append(a)
            swaps=exchange(X,lams,k,gen) if any(lams) else []
            flags=(folder/'STOP').exists()
            if (k+1)%100==0 or flags or k+1==stop:
                checkpoint(folder,k+1,X,streams,gen)
            log.write(json.dumps(dict(epoch=k+1,moves=moves,swaps=swaps,slots=[state(x) for x in X],seconds=time.monotonic()-tic))+'\n');log.flush()
            if flags:break
    print('Stopped after audited epoch',k+1)
if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('new_name');ap.add_argument('end_epoch',type=int)
    source=ap.add_mutually_exclusive_group()
    source.add_argument('--resume',type=Path);source.add_argument('--control',action='store_true')
    a=ap.parse_args()
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    with (home/'test_lanes.lock').open('a+b') as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        run(a.new_name,a.end_epoch,a.resume,a.control)
