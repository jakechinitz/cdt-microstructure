"""Run group-of-four isotropy control. Rebind the generator only for these independent sequence IDs."""
import numpy as np,sys,csv
from pathlib import Path
import zones,joint,cap_report,cap_data,ambient,time_probe,capped,direction_check
old=zones.dirs
def vectors(m,seed):
    if seed not in (6,7):return old(m,seed)
    X=np.random.default_rng(615901+seed).normal(size=((m+3)//4,4,4))
    q,r=np.linalg.qr(X);q*=np.sign(np.diagonal(r,axis1=1,axis2=2))[:,None,:]
    return q.transpose(0,2,1).reshape(-1,4)[:m].copy()
for mod in [joint,cap_report,ambient,time_probe,capped,direction_check]:mod.dirs=vectors
def build(s):
    assert s in (6,7)
    joint.make(s,155)
    for L in [24,40,64,80]:capped.test(s,L)
    time_probe.tables(s,cap_data.paths(s),'cap_forms')
    ambient.make(s)
    z=dict(np.load(f'cap_forms_{s}.npz'));mats=np.load(f'ambient_{s}.npz')['m']
    with open(f'frame_{s}.csv','x',newline='') as f,open(f'frame_{s}_modes.csv','x',newline='') as modes:
        w=csv.writer(f);mw=csv.writer(modes)
        w.writerow(next(csv.reader(open('cap_summary.csv'))))
        mw.writerow(next(csv.reader(open('cap_modes.csv'))))
        for L in [24,40,64,80]:
            base=cap_report.shape('caps',s,L)
            a=cap_report.measure('caps',s,L,z,mats)
            for i,row in enumerate(a):mw.writerow(['caps',s,L,i,*row])
            v=a.mean(0)
            w.writerow(['caps',s,L,*base,*v])
            print(s,L,np.round([base[5],base[8],base[11],base[12],*v[:3],*v[7:]],4),flush=True)
if __name__=='__main__':
    for s in [6,7]:build(s)
