"""Read only. ID comparisons always made within the same original web."""
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import json,time,sys,hashlib,msvcrt
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
root=Path('C:/cdt_phase_test')
early=root/'ordinary5_Fresh16k01'/'discard'
source=root/'ordinary5_Fresh16kFrozen01'/'measurement'
grown=root/'ordinary5_Grown32k01'
stages=[(early,-80000,40000,80000),(source,0,1000,200000),(grown/'ramp',200000,0,16000),(grown/'settle',216000,0,20000),(grown/'measurement',236000,0,200000)]
def read(p):return json.loads(p.read_bytes())
def decode(d):
    rec=read(d/'verified.json')
    info=[]
    for i,m in enumerate(rec['items']):
        f=d/m['file'];s=m['state']
        assert s['id']==i and hashlib.sha256(f.read_bytes()).hexdigest()==m['sha256']
        with np.load(f,allow_pickle=False) as z:
            v=z['v'];p=z['p'][:,1:6]
            ids=v[:,0];layer=v[:,1];orders=np.bincount(p.ravel(),minlength=len(ids))
            mx=np.zeros(40,int);np.maximum.at(mx,layer,orders)
            assert np.array_equal(mx,s['O']) and len(set(ids))==s['N0'] and orders.sum()==s['N4']*5
            next_id=int(z['h'][1])
            assert next_id>ids.max()
        A=(layer>=8)&(layer<26)
        V=np.array(s['V'])
        info.append(dict(order=dict(zip(ids.tolist(),orders.tolist())),sl=dict(zip(ids.tolist(),layer.tolist())),
           A_share=float(V[8:26].sum()/V.sum()),V=V.tolist(),size=int(s['N4']),next=next_id))
    return info
def top(o,sl=None,A=None):
    keys=[k for k in o if A is None or (8<=sl[k]<26)==A]
    return sorted(keys,key=lambda k:(-o[k],k))[:30]
def overlap(core,x,best):
    o=x['order']
    return dict(alive=sum(k in o for k in core),still_top30=len(set(core)&set(best)),
        total_order=sum(o.get(k,0) for k in core),orders=[o.get(k,0) for k in core])
def summarize(x,anchors):
    o=x['order'];best=top(o)
    return dict(top30=best,orders=[o[k] for k in best],A_share=x['A_share'],profile=x['V'],N4=x['size'],
        anchors={label:overlap(core,x,best) for label,core in anchors.items()})
def pending():
    for p,off,lo,hi in stages:
        for t in range(lo,hi+1,1000):
            d=p/('block_%08d'%t)
            if not (d/'verified.json').exists():return
            yield d,t+off
def record():
    output=here/'tracked.jsonl';last={};anchor=[{},{}];previous=None
    if output.exists():
        for l in output.open():
            row=json.loads(l);last[row['path']]=row
            for i,x in enumerate(row['webs']):anchor[i].update(x.get('added',{}))
        if row:=next(reversed(last.values()),None):previous=decode(Path(row['path']))
    while True:
        for d,t in pending():
            if str(d) in last:continue
            pair=decode(d)
            data=[]
            for i,x in enumerate(pair):
                if previous:
                    prev=previous[i];assert x['next']>=prev['next']
                    assert all(prev['sl'].get(k,v)==v for k,v in x['sl'].items())
                    assert all(k>=prev['next'] or k in prev['sl'] for k in x['sl'])
                added={}
                if t in (0,100000,150000,200000) and d.parent in [early,source]:
                    added[str(t)]=top(x['order'])
                    if i==0 and t in (100000,150000,200000):
                        for a in [True,False]:
                            added[str(t)+('_A' if a else '_B')]=top(x['order'],x['sl'],a)
                anchor[i].update(added)
                data.append(dict(added=added,**summarize(x,anchor[i])))
            item=dict(path=str(d),t=t,webs=data)
            with output.open('a') as f:f.write(json.dumps(item,separators=(',',':'))+'\n')
            last[str(d)]=True
            previous=pair
            if t%20000==0:print('tracked',d,flush=True)
        if '--watch' not in sys.argv or (here/'STOP').exists() or (grown/'measurement'/'block_00200000'/'verified.json').exists() and str(grown/'measurement'/'block_00200000') in last:return
        if not any(psutil.pid_exists(n) for n in [31656,63176]):return
        time.sleep(40)
def survival():
    allrows=[(t,decode(p)) for p,t in pending() if t%4000==0 and t<=184000]
    for i in range(2):
        for lo in (-40000,0):
            f=[v[i] for t,v in allrows if t>=lo]
            for lag in (1,10,20):
                ans=[]
                for x,y in zip(f,f[lag:]):
                    o=x['order'];q=y['order']
                    c=sorted(o,key=o.get)[-30:]
                    a=overlap(c,y,sorted(q,key=q.get)[-30:])
                    ans.append([len(o.keys()&q.keys())/len(o),a['alive']/30,a['still_top30']/30])
                print(i+1,lo,len(f),lag*4000,np.mean(ans,0).round(4),'origins',len(ans),flush=True)
if __name__=='__main__':
    if '--survival' in sys.argv:survival()
    else:
        with (here/'watch.lock').open('a+b') as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1);record()
