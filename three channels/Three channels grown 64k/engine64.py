"""Ordinary production adapter and deterministic checks. No launch on import."""
import os, sys, json, math, hashlib, datetime as dt, time, shutil, msvcrt
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
DRAFT=BASE/'Three channels 64k draft'
FAST=BASE/'R3 collective moves'
sys.path[:0]=[str(BASE/'Three channels opposite 32k'),str(FAST),str(DRAFT)]
import analysis32 as a
import opposite as o
from opposite import G,grade,sha,read,log,d,check,np,psutil,p,write
import fast, baseline
from geometry import Geometry
RUN=p/'ordinary3_FastGrown64k01'
PARENT=o.data/'block_00200000'
PRIOR=o.source/'score_20261231_014014_954857'/'results.json'
LOCK=HERE/'PLAN.json'
MARKS='66121386462d26580892d4884017d399e9cf7c190a3c121c0762a02b0e9ad08b'
PHASES=[('ramp',32000),('settle',600000),('measurement',200000)]
K=o.K
def now():return dt.datetime.now().astimezone().isoformat(timespec='seconds')
def marks():
    f=HERE/'MARKS.sha256'
    check(sha(f)==MARKS,'mark digest')
    for l in f.read_text(encoding='utf8').splitlines():
        h,path=l.split('  ',1)
        check(sha(Path(path))==h,path)
def schedule(label,n):
    return 32000+2*((n+1)//2) if label=='ramp' else (32000 if label=='test32' else 64000)
def cp(k,t=64000):return (*G.parent.FIX,float(k),.001,float(t))
def identity():
    return dict(marks=MARKS,reference=d.signature(),wrapper=sha(FAST/'fast.py'),fast=sha(FAST/'test2.dll'),adapter=sha(HERE/'engine64.py'))
def arr(f):
    with np.load(f,allow_pickle=False) as q:return tuple(q[k] for k in 'hvp')
def state(data,i,engine=fast.Fast):
    g=engine(data);g.audit();m=g.info()
    check(all(np.array_equal(l,r) for l,r in zip(data,g.pack())),'reloaded arrays')
    return dict(id=i,g=g,m=m,q=d.score(m))
def unpack(path):
    h=read(path/'verified.json')
    X=[]
    for i,item in enumerate(h['items']):
        f=path/item['file']
        check(item['file']==str(i)+'.npz' and sha(f)==item['sha256'],'packed hash')
        x=state(arr(f),i)
        check(d.state(x)==item['state'] and x['g'].counts()[0]==40,'reader')
        X.append(x)
    check(len(X)==2 and len(set(h['streams']))==2 and all(len(s)==64 for s in h['streams']),'two streams')
    gen=np.random.default_rng(0);gen.bit_generator.state=h['random']
    return X,h['streams'],gen
def checkpoint(folder,t,X,streams,gen):
    dest=folder/f'block_{t:08d}';dest.mkdir()
    items=[]
    for i,x in enumerate(X):
        g=x['g'];g.audit()
        h,v,z=g.pack()
        check(g.info()==x['m'] and h[3]+h[4]<2**31 and h[1]<2**63-10**12 and h[2]<2**63-10**12,'audit and capacities')
        f=dest/f'{i}.npz'
        with f.open('xb') as out:np.savez(out,h=h,v=v,p=z)
        items.append(dict(file=f.name,sha256=sha(f),state=d.state(x)))
    meta=dict(epoch=t,items=items,streams=streams,random=gen.bit_generator.state,signature=identity())
    d.write(dest/'verified.json',meta)
    return meta
def four(x,k,seed,stream,label,end):
    g=x['g'];counts=[];total=np.zeros((7,3),'i8')
    for n in range(end-3,end+1):
        target=schedule(label,n)
        stream,stats=g.step(cp(k,target),G.attempts(target),seed,stream)
        h=g.counts()
        check(h[0]==40 and h[5]+h[6]==h[4] and abs(h[5]-target)<.04*target,'volume or counts')
        counts.append([int(h[5]),int(h[6])]);total+=stats
    x['m']=g.info();x['q']=d.score(x['m'])
    return stream,counts,total.tolist()
def update(phase,end,shift,k,applied):
    if phase=='settle' and end<=60000:
        if end>40000:applied.append(k)
        if end<60000:return float(k+np.clip(.0005*shift.mean(),-.003,.003))
        check(len(applied)==20,'freeze window')
        return math.fsum(applied)/20
    return k
def fixture():
    # S3 = join of two cycles. 25 x 32 tetrahedra per slice, K = 40.
    K0=40; n=57
    v=np.asarray([(1000000000000+i,i//n) for i in range(n*K0)],'i8')
    z=np.full((128000,11),-1,'i8')
    pending={};u=0
    for t in range(K0):
        for i in range(25):
            for j in range(32):
                q=sorted((i,(i+1)%25,25+j,25+(j+1)%32))
                for c in range(4):
                    w=tuple(sorted([t*n+x for x in q[:c+1]]+[((t+1)%K0)*n+x for x in q[c:]]))
                    z[u,:6]=(u,*w)
                    for l in range(5):
                        key=w[:l]+w[l+1:]
                        if key in pending:
                            a0,b=pending.pop(key);z[u,l+6]=a0;z[a0,b+6]=u
                        else:pending[key]=(u,l)
                    u+=1
    check(not pending and u==len(z) and np.all(z>=0),'fixture')
    return np.array([K0,v[-1,0]+1,u,len(v),u],'i8'),v,z
def equal(x,y):
    check(d.state(x)==d.state(y),'snapshot mismatch')
    for g in (x['g'],y['g']):g.audit()
    check(all(np.array_equal(u,v) for u,v in zip(x['g'].pack(),y['g'].pack())),'packed mismatch')
def replay(data,seed,stream,label,k,i):
    x=state(data,i);y=state(data,i,Geometry)
    start=time.monotonic();ref=stream;initial=x['m']['N41']
    attempts=0
    for end in (4,8):
        s=four(x,k,seed,stream,label,end)
        t=four(y,k,seed,ref,label,end)
        check(s==t,'RNG, per-sweep counts, move table')
        equal(x,y)
        stream,ref=s[0],t[0]
        attempts+=sum(map(sum,s[2]))
        if end==4:x=state(x['g'].pack(),i)
    return dict(label=label,id=i,attempts=attempts,initial_N41=initial,
                exact=True,profiles=True,audits=True,restart=True,seconds=time.monotonic()-start)
def check_parent():
    marks();d.safety()
    plan=o.verify()
    check(plan==read(o.out/'design.json') and read(o.out/'launch.json')['lock']==sha(o.LOCK),'predecessor design')
    c=G.verify()
    meta=read(o.data/'complete.json')
    h=read(PARENT/'verified.json')
    check(sha(PARENT/'verified.json')==meta['endhash']=='2c70bc4524c78d2fa4740b2a5fdc1d0406d6bf405bd75d5aa4e5e7887b9b1b43','parent manifest')
    check(meta['end']==h['epoch']==200000 and h['signature']==d.signature()==c['signature'],'parent end')
    check(meta['cp']==o.CP==list(cp(K,32000)),'settings')
    check([x['seed'] for x in c['origins']]==[312558,332639] and len(set(c['streams']))==2,'ancestry')
    check(sha(PRIOR)==read(o.out/'launch.json')['previous']['score_hash'],'original score')
    check(sha(o.data/'profiles.jsonl')==meta['profiles'],'parent traces')
    for i,q in enumerate(h['items']):
        check(q['sha256']==sha(PARENT/q['file'])==read(DRAFT/'BASELINE_32K.json')[f'web{i+1}']['sha256'],'lineage')
    return c['streams']
def preflight():
    seeds=check_parent()
    check(G.attempts(64000)==112640 and schedule('ramp',32000)==64000 and schedule('ramp',1)==32002,'schedule')
    streams=read(PARENT/'verified.json')['streams']
    results=[]
    for i in range(2):
        for label in ['test32','ramp']:
            results.append(replay(arr(PARENT/f'{i}.npz'),seeds[i],streams[i],label,K,i))
            log(results[-1])
    data=fixture()
    for i in range(2):
        results.append(replay(data,seeds[i],streams[i],'settle',K,i))
        log(results[-1])
    return results
