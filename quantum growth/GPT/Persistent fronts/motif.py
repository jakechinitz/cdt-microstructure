"""Prediction for an ideal from minimal completions of a point with 0,1,2,3 predecessors."""
from pathlib import Path
import csv,numpy as np,itertools
root=Path(__file__).resolve().parent/'cache'
sites=list(itertools.product(range(2),repeat=3))
masks=[(1,0),(3,1),(15,7),(255,127)]
C=np.array([float(r['cost']) for r in csv.DictReader((root/'main.csv').open())])
V=np.loadtxt(root/'volumes.csv',delimiter=',',skiprows=1)[:,1:]
ts=np.arange(-5,10)+.5
inc=np.array([C[a]-C[b] for a,b in masks])
response=np.array([V[a]-V[b] for a,b in masks])
def predict(S,t=ts):
    val=0.; v=np.zeros(len(t))
    for x in S:
        j=sum(i>0 for i in x)
        val+=inc[j]
        v+=np.interp(t-sum(x)+j,ts,response[j],left=0,right=0)
    return val,v
def ideal(S):
    return all(x[:j]+(u-1,)+x[j+1:] in S for x in S for j,u in enumerate(x) if u)
if __name__=='__main__':
    print('cost per event',inc)
    print('slice response',np.round(response,6))
    for m in range(256):
        S=[p for i,p in enumerate(sites) if m>>i&1]
        if ideal(S):
            c,v=predict(S)
            assert abs(c-C[m])<1.e-11
            if abs(v-V[m]).max()>1.e-10:print(m,abs(v-V[m]).max())
