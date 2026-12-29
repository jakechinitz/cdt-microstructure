from pathlib import Path
import os,sys,struct,time,json,msvcrt,traceback,csv
from concurrent.futures import ThreadPoolExecutor
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[name]='1'
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent))
from cutoff_queue import q,old,previous,save,sha,inputs,root as replay
from control_replay import run,check,decode,expand
from cutoff_report import one,frames,score,stat,fw,np
if not __debug__:raise RuntimeError('Assertions required')
hold=q.root/'PAUSE'
mark=b'Recovery8192 gate, 27 Dec 2026'
seeds=dict(limited=8192911,free1=8192912,free2=8192913,free3=8192914)
def kind(a):return 'guarded' if a=='limited' else 'whole'
def paused():
 return any((d/'PAUSE').exists() for d in (home,q.here,q.prev,q.prev/'production',q.base_main,q.base_main/'Twenty')) or not hold.exists() or hold.read_bytes()!=mark
def startfile(a):return home/a/'initial.state'
def prepare():
 src=previous(10,'even',100000)
 assert sha(src)==json.loads((old/'block_100000.json').read_text())['output_hash']
 raw=expand(src.read_bytes(),10)
 assert decode(raw,10)[:3]==(100000,451,8198)
 hashes={}
 for a,s in seeds.items():
    # Reproduce native seeding and 99 initial xoshiro256** steps.
    M=2**64-1
    b,c,d,e=1^((s*0x9e3779b97f4a7c15)&M),2,3,4
    for _ in range(99):
        tmp=(c<<17)&M
        d^=b;e^=c;c^=d;b^=e;d^=tmp;e=((e<<45)&M)|(e>>19)
    buf=bytearray(raw)
    struct.pack_into('<4Q',buf,8,b,c,d,e)
    struct.pack_into('<Q',buf,72,s)
    assert buf[:8]==raw[:8] and buf[40:72]==raw[40:72] and buf[80:]==raw[80:]
    save(startfile(a),bytes(buf))
    hashes[a]=sha(startfile(a))
 assert len(set(hashes.values()))==4
 assert inputs()==json.loads((replay/'inputs.json').read_text())
 assert (home/'contact/whole.csv').read_bytes()==(home/'contact/guarded.csv').read_bytes()
 files=[Path(__file__),home/'PLAN.md',q.base_main/'Stutter/scores.py',q.base_main/'Stutter/stutter.py',q.base_main/'Twenty/width.py',q.here/'cutoff_report.py']
 save(home/'sealed.json',json.dumps(dict(source=sha(src),seeds=seeds,hashes=hashes,code={f.name:sha(f) for f in files}),indent=1).encode())
def records(a):
 return [json.loads(p.read_text()) for p in sorted((home/a).glob('block_*.json'))]
def restore(a,deep=False):
 src=startfile(a);end=100000
 for r in records(a):
    assert r['start']==end and r['end']==end+800 and r['input_hash']==sha(src)
    assert r['engine']==kind(a) and r['exe_hash']==sha(q.here/(kind(a)+'10')/'native.exe')
    end=r['end'];folder=home/a/r['dir'];src=folder/'next.state'
    assert end<=200000 and r['output_hash']==sha(src)
    if deep:check(folder,10,end-800,end,8192)
 return src,end
def lane(a):
 try:
    src,end=restore(a)
    while end<200000:
        if paused():return False
        assert q.shutil.disk_usage(home).free>6*2**30
        out=home/a/('w%d_%d'%(end,time.time_ns()))
        q.log(a,'start',end)
        r=run(out,10,800,source=src,target=8192,kind=kind(a))
        assert r['start']==end and r['end']==end+800
        src=out/'next.state';end=r['end']
        r.update(dir=out.name,finished=q.stamp())
        p=out/'commit.tmp';p.write_text(json.dumps(r,indent=1));p.rename(home/a/('block_%06d.json'%end))
        q.log(a,'verified',end-100000,'additional sweeps',round(r['elapsed'],2))
    return True
 except Exception:
    (home/'PAUSE').touch(exist_ok=True)
    q.log(a,'ERROR',traceback.format_exc());raise
def stats(a,lo,hi):
 folder=old if a=='baseline' else home/a
 vs=[];ds=[]
 for p in sorted(folder.glob('block_*.json')):
    r=json.loads(p.read_text())
    if r['end']<=lo or r['start']>=hi:continue
    pre=folder/r['dir']/('next_%07d'%r['start'])
    for sw,b in frames([pre.with_suffix('.bin')]):
        if lo<sw<=hi:
            m,_,_=one(b,10)
            ds.append([sw,*score(m)])
    with pre.with_suffix('.vol').open() as f:
        for v in csv.reader(f):
            if lo<int(v[0])<=hi:vs.append([int(v[0]),int(v[4]),*map(int,v[5:])])
 assert [r[0] for r in ds]==list(range((lo//200+1)*200,hi+1,200))
 assert [r[0] for r in vs]==list(range((lo//10+1)*10,hi+1,10))
 X=np.array(ds);V=np.array(vs)
 assert np.isfinite(X).all()
 return dict(window=[lo,hi],frames=len(ds),T=float(X[:,1].mean()),amp=float(X[:,2].mean()),rank=float(X[:,3].mean()),
     negative=float(X[:,4].mean()),T_stats=stat(X[:,1]),amplitude_stats=stat(X[:,2]),mean_peak=float(V[:,1].mean()),
     max_peak=int(V[:,1].max()),width=float(fw(V[:,2:]).mean()))
def base():
 b=stats('baseline',66666,100000)
 save(home/'baseline.json',json.dumps(b,indent=1).encode());return b
def evaluate():
 b=base();d={}
 for a in seeds:
    assert restore(a,True)[1]==200000
    windows=[stats(a,lo,200000) for lo in (133333,190000)]
    d[a]=dict(windows=windows,recovered=all(w['T']>0 and w['amp']<b['amp']/2 for w in windows))
    q.log(a,d[a])
 n=sum(d[a]['recovered'] for a in seeds if a.startswith('free'))
 save(home/'verdict.json',json.dumps(dict(baseline=b,results=d,freed_recovered=n,release=n>=2),indent=1).encode())
 return n>=2
def main():
 with (q.root/'controller.lock').open('a+b') as f:
    f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
    assert (replay/'PAUSE').exists() and not paused()
    q.preflight();assert q.ready() and not any(q.root.glob('*/block_*.json'))
    prepare()
    q.log('recovery',os.getpid(),'baseline',base())
    with ThreadPoolExecutor(4) as pool:ok=list(pool.map(lane,seeds))
    if not all(ok) or paused():return q.log('recovery paused')
    prepare()
    if not evaluate():return q.log('16k held, recovery gate failed')
    q.preflight()
    if paused():return q.log('paused before release')
    hold.rename(home/'passed_production_hold.txt')
    q.log('gate passed, releasing production')
 if not q.paused():q.main()
if __name__=='__main__':
 if sys.argv[1:]==['start']:main()
 elif sys.argv[1:]==['status']:
    for a in seeds:
        r=records(a);print(a,len(r)*800,'of 100000',r[-1]['elapsed'] if r else '-')
    print('16k held',hold.exists(),'verdict exists',(home/'verdict.json').exists())
 else:raise SystemExit('use start or status')
