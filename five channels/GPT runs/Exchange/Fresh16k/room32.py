"""Read-only packing check. Does not select configurations."""
from continue16_frozen import OUT,lines
from clearance import *
def room(rows,i,b):
    result={}
    for level in (.01,.05,.1):
        lengths=[span(r['slots'][i]['V'],level) for r in rows]
        gap=40-np.ceil(np.asarray(lengths)*b)
        result[str(level)]=dict(median=float(np.median(gap)),p05=float(np.percentile(gap,5)),fraction8=float(np.mean(gap>=8)),n=len(gap))
    return result
def assess():
    rows=[r for r in monitor.stream(src,first+6250) if r['epoch']<=first+12500 and (r['epoch']-first)%50==0]
    check(len(rows)==125 and read(src/'design.json')['lams']==[0.]*4,'64k control')
    result={name:room(rows,i,2**(-.25)) for name,i in [('C40',1),('C15',3)]}
    rows=[r for r in lines(OUT/'measurement'/'profiles.jsonl') if 100000<r['sweeps']<=160000 and r['sweeps']%200==0]
    check(len(rows)==300,'16k prefix')
    result.update({name:room(rows,i,2**.25) for i,name in enumerate(['fresh16171','fresh16399'])})
    return result
if __name__=='__main__':
    report=assess()
    for n,m in report.items():print(n,m['0.05'],flush=True)
    d.write(base/'room32.json',report)
