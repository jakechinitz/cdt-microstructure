from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,subprocess,math,struct,json,time,csv,datetime,ctypes
starts=dict(thin=1007311,spread=1007329,contactA=1007351,contactB=1007357)
def read(p):
    with open(p) as f:return list(csv.reader(f))
def check(s,a,b,seed):
    v=read(s+'.vol');c=read(s+'.csv');g=read(s+'.geom')
    assert [int(r[0]) for r in v]==list(range(a+10,b+1,10))
    assert [int(r[0]) for r in g]==[int(r[0]) for r in c]==list(range(a+100,b+1,100))
    for r in v:
        h=list(map(int,r[5:]));M=int(r[1]);assert len(h)==10 and sum(h)==M
        assert abs(math.hypot(sum(q*math.sin(j*math.pi/5) for j,q in enumerate(h)),sum(q*math.cos(j*math.pi/5) for j,q in enumerate(h)))/M-float(r[3]))<1.e-9
    for r,p,z in zip(v[9::10],c,g):
        assert r[:3]==p[:3] and r[4]==p[3] and int(z[7])==0
        m,n=map(int,r[1:3]);assert abs(n*math.log(4)-.8*m-.02*(m-1024)**2-float(z[2]))<1e-6
    with open(s+'.bin','rb') as f:
        for j in range((a//200+1)*200,b+1,200):
            k,m=struct.unpack('<ii',f.read(8));assert j==k and m==int(v[(k-a)//10-1][1]) and len(f.read(30*m))==30*m
        assert not f.read(1)
    t=Path(s+'.state');assert t.stat().st_size==720208
    with t.open('rb') as f:assert struct.unpack('<QQ',f.read(16))==(b,seed)
    return v[-1][1:3]
def history(n):
    out=[];last=0
    for path in sorted(Path('data').glob(n+'_*.done')):
        try:d=json.loads(path.read_text())
        except json.JSONDecodeError:continue
        assert d['a']==last and d['seed']==starts[n]
        out.append(d);last=d['b']
    return out
def worker(n):
    records=history(n);a=records[-1]['b'] if records else 0
    if a==100000:return
    old=records[-1]['stem']+'.state' if records else '-'
    b=a+2500
    stem=f'data/{n}_{a:07d}_{time.time_ns()}'
    command=['./longer.exe',stem,'../Replica exchange/'+n+'_on_3000',str(starts[n]),str(a),str(b),old]
    now=time.monotonic()
    with open(stem+'.log','x') as f:
        proc=subprocess.Popen(command,stderr=f,creationflags=subprocess.IDLE_PRIORITY_CLASS|subprocess.CREATE_NO_WINDOW)
        print(datetime.datetime.now().isoformat(),n,a,b,proc.pid,flush=True)
        assert proc.wait()==0,stem
    seconds=time.monotonic()-now
    final=check(stem,a,b,starts[n]);stats=Path(stem+'.log').read_text().strip().split()
    assert stats[:4]==['OK',str(b),*final] and int(stats[4])==10*(b-a)
    with open(stem+'.done','x') as f:
        json.dump(dict(a=a,b=b,seed=starts[n],stem=stem,seconds=seconds,accepted=int(stats[5])),f)
    print('Checked',n,b,round(seconds,2),stats[5],flush=True)
def main():
    assert __debug__ and Path('longer.exe').is_file()
    import msvcrt
    Path('data').mkdir(exist_ok=True)
    with open('data/controller.lock','a+b') as lock:
        lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        check('smoke',0,200,230097);check('resume',200,300,230097)
        assert read('smoke.vol')[-1][5:]==read('../Vertex relocation/thin_mixed1.csv')[0][18:]
        with ThreadPoolExecutor(2) as pool:
            for j in range(40):
                tasks=[n for n in starts if len(history(n))<=j]
                list(pool.map(worker,tasks))
        print('Complete. All four histories verified.',flush=True)
        with open('final.txt','x') as f:
            subprocess.run([sys.executable,'-B','status.py'],stdout=f,check=True)
if __name__=='__main__':main()
