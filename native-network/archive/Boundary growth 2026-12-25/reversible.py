"""Scatter signed amplitudes using one four-port coin. Check the closed wave equation and reversibility."""
from signal_mesh import mesh
import numpy as np,csv
def trial(m,ticks=160):
    G,off,N,_=mesh(m,31,m//2)
    n=len(G)
    rank=np.arange(4)
    a=np.zeros((n,4));a[0,:]=.5;initial=a.copy()
    coin=lambda x:2*x.mean(1)[:,None]-x
    route=lambda x:x[G,rank]
    prev=route(a).mean(1)
    err=0;norm=0;loss=0
    for t in range(ticks):
        u=a.mean(1)
        f=coin(a)
        loss=max(loss,abs(f.sum(1)-a.sum(1)).max())
        a=route(f)
        pred=2*u[G].mean(1)-prev
        err=max(err,abs(pred-a.mean(1)).max())
        norm=max(norm,abs((a*a).sum()-1))
        prev=u
    for t in range(ticks):a=coin(route(a))
    return [m,n,ticks,norm,loss,err,np.linalg.norm(a-initial)]
if __name__=='__main__':
    with open('reversible.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m n ticks norm_error local_sum_error recurrence_error undo_error'.split())
        for m in [7,9,13]:
            row=trial(m);w.writerow(row);print(row,flush=True)
