import sys,ctypes,json,math
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from paired_50k import d,check,monitor,read,first,folders
import numpy as np
src=folders[1].parent/'exchange5_O50k01R1'
def span(q,f):
    z=np.asarray(q,dtype=float)-10
    if min(z)<0 or max(z)<=0:raise ValueError('layer minimum')
    idx=np.flatnonzero(z>f*max(z))
    return len(z)+1-int(np.diff(np.r_[idx,idx[0]+len(z)]).max())
def test():
    check(span([11,10,10,11],.05)==2 and span([11,11,11,11],.05)==4,'cyclic span')
    rows=[r for r in monitor.stream(src,first+6250) if r['epoch']<=first+12500 and (r['epoch']-first)%50==0]
    check(len(rows)==125 and read(src/'design.json')['lams']==[0.]*4,'controls')
    summary={}
    for i in [1,3]:
        for f in [.01,.05,.1]:
            z=[span(r['slots'][i]['V'],f) for r in rows]
            gap=40-np.ceil(np.array(z)/math.sqrt(2))
            summary[str((i,f))]=dict(n=len(z),median_span64=float(np.median(z)),spare16=np.percentile(gap,[0,5,50,95,100]).tolist(),at_least_eight=float(np.mean(gap>=8)))
    return dict(ok=all(summary[str((i,.05))]['at_least_eight']>=.95 for i in (1,3)),summary=summary)
if __name__=='__main__':
    r=test();print(r);d.write(base/'clearance.json',r)
