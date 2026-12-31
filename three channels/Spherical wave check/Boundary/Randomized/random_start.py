from pathlib import Path
import sys
here0=Path(__file__).resolve().parent
sys.path.insert(0,str(here0.parent))
from rig import *
from time import perf_counter
def fresh(source,seed):
    rng=np.random.default_rng(seed)
    g=np.where(rng.random((4,6,6)).argsort(axis=0)<2,1,-1)
    amp=np.sign(np.cos(2*np.pi*(np.arange(6)+.15)/6)).astype(int)
    g[:,:,0]=np.where(np.arange(4)[:,None]<2+source*amp,1,-1)
    assert not g[:,:,1:].sum(0).any()
    p,v=mesh(6,g,(4,3))
    v=np.sort(v,axis=1);n=neighbors(v,len(p))
    data=(np.array([6,len(p),len(v),len(p),len(v)]),np.c_[np.arange(len(p)),p[:,3]],np.c_[np.arange(len(v)),v,n])
    assert keys(data)[0]==keys(start(source)[0])[0]
    return data,p
def calibration():
    job=guard.limit()
    guard.gate()
    c=4912
    G=[api.Geometry(fresh(src,84021+i)[0]) for i,src in enumerate((2,-2))]
    for g in G:g.audit()
    S=['','']
    rows=[]
    put(here0/'cal_start.json',dict(plan=sha(here0/'PLAN.md'),script=sha(Path(__file__)),cp=cp(c)))
    for j in range(8):
        levels=[]
        for i,g in enumerate(G):
            row=[]
            for a in range(10):
                S[i],_=step(g,51840,cp(c),54117+i,S[i])
                row.append(int(g.counts()[5]))
            levels.append(row)
        err=float(np.mean(levels)-5184)
        nxt=c-int(2*round(np.clip(err,-80,80)/2)) if j>0 else c
        print(j,c,np.mean(levels,1),round(err,2),nxt,guard.mem(),flush=True)
        rows.append(dict(c=c,levels=levels,error=err,next=nxt))
        c=nxt
    for g in G:g.audit()
    put(here0/'calibration.json',dict(rows=rows,c=c,cp=cp(c)))
if __name__=='__main__':calibration()
