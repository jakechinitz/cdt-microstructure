from frames import vectors
from cap_data import read
from mixed import evaluate,make,normals
import csv,numpy as np
from pathlib import Path
def group(s):
    paths=list(read('caps',s,80))[::5]
    n=max(x.max() for x in paths)
    u=vectors(n,s);g=np.load(f'joint_{s}.npz')
    pairs=np.zeros((n+1,n+1),np.bool_)
    for x in paths:
        a=x[:-1];b=x[1:]
        pairs[np.minimum(a,b),np.maximum(a,b)]=True
    p,w=normals(u)
    tab=make(u,p,w,pairs,g['h'])
    prev=np.load(f'ambient_{s}.npz')['m']
    for a,b in zip(*np.where(pairs)):
        assert np.allclose(tab[a,b-a,:,:4,:4],prev[a,b-a],rtol=1e-8,atol=1e-7)
    with open(f'mixed_{s}.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['index']+[f'constant{j}' for j in range(4)]+[f'mixed{j}' for j in range(8)])
        rows=[]
        for i,x in enumerate(paths):
            row=evaluate(x,tab,g['v'],u);w.writerow([5*i,*row]);rows.append(row)
        print(s,np.round(np.mean(rows,axis=0),5),flush=True)
if __name__=='__main__':
    for s in [0,6,7]:
        if Path(f'ambient_{s}.npz').exists() and not Path(f'mixed_{s}.csv').exists():group(s)
