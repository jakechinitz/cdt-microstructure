import csv
import numpy as np
from analyze import summarize,score
from pathlib import Path
from math import pi
def read(r):
    T,L,seed=int(r['T']),int(r['L']),int(r['model'][1:])
    name=r['folder'];g=np.load(f'joint_{seed}.npz')
    m=np.vstack([np.load(Path(name)/f'd{seed}_{L}_{T}_{i}.npz')['m'] for i in range(3)]).astype(float)
    cell=16*m*(m-1)*(m-2)
    mat,obs=summarize(cell-384+1)
    p=mat.mean(0);fit=score(p)
    m=m.astype(int)
    q=g['v'][m]-g['v'][4];a=summarize(q+1)[0].mean(0)
    assert abs(q.sum(1).mean()+T*g['v'][4]-float(r['actual_budget']))<1e-4
    R=(3*q.sum(1).mean()/(8*pi**2))**.25
    b=4*pi*g['B'][m,np.roll(m,-1,axis=1)]
    raw=b.sum(1).mean()/(16*pi**2*R**2)
    sub=raw-T/(pi*R**2)
    cm=q@np.exp(2j*pi*np.arange(T)/T)
    centre=np.angle(cm)*T/(2*pi)
    s=np.arange(T)-T//2
    t=centre[:,None]-0.5+s;f=np.floor(t).astype(int);d=t-f
    I=np.arange(len(q))[:,None]
    h=(b[I,f%T]*(1-d)+b[I,(f+1)%T]*d).mean(0)
    def primitive(t):
        z=np.sin(np.clip(t/R,-pi/2,pi/2))
        return 6*pi**2*R**2*(z+z**3/3)
    theory=primitive(s+.5)-primitive(s-.5)
    mask=abs(s)<R
    mid=h[mask].sum()/theory[mask].sum()
    err=np.linalg.norm((h-theory)[mask])/np.linalg.norm(theory[mask])
    on=q>q.max(1)[:,None]*.1
    single=((on&~np.roll(on,1,axis=1)).sum(1)==1).mean()
    out=[name,seed,L,T,float(r['actual_budget']),single,cell.sum(1).mean(),obs[:,0].mean(),p.max(),fit[1],np.linalg.norm(a/a.sum()-p/p.sum())/np.linalg.norm(a/a.sum()),R,raw,sub,mid,err]
    print(name,seed,L,np.round([single,fit[1],out[10],raw,sub,mid,err],4),flush=True)
    return out
if __name__=='__main__':
    import sys
    with open(sys.argv[1],'x',newline='') as f:
        w=csv.writer(f);w.writerow('folder seed L T M single tetra_ticks width peak cell_cos_error readout_error R B_raw B_sub B_middle middle_error'.split())
        for path in sys.argv[2:]:
            for row in csv.DictReader(open(path)):
                if row['folder'] in ('together','holdout','recheck','extended'):w.writerow(read(row))
