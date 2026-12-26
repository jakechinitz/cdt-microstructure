from local_run import *
from scipy.signal import resample
def audit():
    baseline=np.load(folder/'screen_20261226_140202_342544/wave.npz')['ref']
    n=27
    finer=reference(3,'mixed',3,n,200)
    rows=[]
    for j in [2,3,4,5,6,8,12]:
        x=baseline[j]
        for ax in [1,2,3]:x=resample(x,n,axis=ax)
        rows.append(dict(t=j/4,errors=[float(np.linalg.norm(a-b)/np.linalg.norm(b)) for a,b in zip(x,finer[j])]))
    return rows
if __name__=='__main__':
    o=dest('controls')
    rows=audit();print('reference',rows,flush=True);write(o/'reference.json',rows)
    ref=np.load(folder/'screen_20261226_140202_342544/wave.npz')['ref']
    for name,kw in [('half_dt',dict(mult=2)),('same_dt',{}),('fixed',dict(style='fixed')),('disconnected',dict(link=0.,style='fixed'))]:
        d=solve(9,1281,3,3,ref=ref if name!='disconnected' else None,**kw)
        write(o/(name+'.json'),d);print(name,d['rows'][-1],flush=True)
