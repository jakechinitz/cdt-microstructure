"""Independent reader. Read only fully saved blocks, store in this study folder."""
import os,time,sys
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
from hump_metrics import *
folders.update(flat='ordinary3_Fresh16k01/settle',ramp='ordinary3_Grown32k01/ramp')
phases=[('flat',80000),('16',200000),('ramp',16000),('32',300000),('final',200000)]
def read(f):return json.loads(f.read_bytes())
def loadmeta(phase,t):return root/folders[phase]/('block_%08d'%t)/'verified.json'
def reference(phase,t,j):
    a,v,r=new(phase,t,j);top,g=peak_data(a,v,r)
    p,mask=stats(np.array(r['V'])//2,g[:,0])
    return top,mask,(1 if p>0 else -1)
def getref(size,j):
    p,t=('flat',0) if size==16 else ('16',200000)
    base,bmask,_=reference(p,t,j)
    early,emask,s=reference('flat' if size==16 else '32',10000,j)
    return base,bmask,early,emask,s
def counts(obj,idx):
    return [sum(obj[k][i] for i in idx) for k in ('alive','top3','leading')]+[len(idx)]
def run(phase,begin,stop,output):
    size=16 if phase in ('flat','16') else 32
    refs=[getref(size,j) for j in range(2)]
    ordered=[n for n,_ in phases];a0=ordered.index(phase)
    if a0:
        prev,last=phases[a0-1]
        x=read(loadmeta(prev,last));y=read(loadmeta(phase,0))
        assert all(x[k]==y[k] for k in ('items','signature','streams','random'))
    with open(output,'x') as f:
        for t in range(begin,stop+1,1000):
            meta=read(loadmeta(phase,t))
            for j,(base,bmask,early,emask,s) in enumerate(refs):
                a,v,r=new(phase,t,j);assert r['id']==j
                top,g=peak_data(a,v,r)
                calc=t%10000==0 or (t==stop and phase=='ramp')
                u=row(a,v,r,top,g,s,early,base,(size*10000000+t+j*1000000+19) if calc else None)
                b=u['baseline'];e=u['early']
                # Separate fixed parent, present-day profile, and early at this same size.
                extra=dict(all_previous=counts(b,range(40)),initial_hump=counts(b,bmask),current_hump=counts(b,u['mask']),
                    early_high=counts(e,[i for i in emask if (-1)**i==s]),early_low=counts(e,[i for i in emask if (-1)**i!=s]),
                    initial_high=counts(b,[i for i in bmask if (-1)**i==s]),initial_low=counts(b,[i for i in bmask if (-1)**i!=s]))
                z=dict(size=size,phase=phase,t=t,web=j+1,sha=meta['items'][j]['sha256'],**extra,**u)
                print(json.dumps(z,separators=(',',':')),file=f,flush=True)
    print(phase,begin,stop,'verified both',flush=True)
def score_summary(size):
    path=root/folders['16' if size==16 else 'final']
    return next(path.parent.glob('score_*/results.json'),None)
def monitor():
    run32=(root/folders['32']).parent
    pid=read(run32/'launch.json')['pid'];deadline=time.monotonic()+86400
    print('Waiting for separate production scores',pid,flush=True)
    while time.monotonic()<deadline:
        path=score_summary(32)
        if path and (run32/'complete.json').exists():
            try:assert sorted(read(path)['branches'])==['web1','web2']
            except json.JSONDecodeError:time.sleep(3);continue
            run('32',221000,300000,'frame_settle_late.jsonl')
            run('final',0,200000,'frame_final.jsonl')
            import frame_report
            frame_report.summarize(True)
            return
        if not d.psutil.pid_exists(pid):
            print('Production ended without final scores',flush=True);return
        time.sleep(120)
    print('24 h timeout',flush=True)
if __name__=='__main__':
    if sys.argv[1:]==['now']:
        for q,end in phases[:4]:
            run(q,0,min(end,220000),'frame_'+q+'.jsonl')
    elif sys.argv[1:]==['watch']:monitor()
