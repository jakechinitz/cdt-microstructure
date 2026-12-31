"""Finite local checks independent of the saved geometries."""
import os,sys,json
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'Label trace and geometry'))
import trace_check as tc
os.chdir(here)
def one(W):
    # K5 nodes A,B,C,D,E. Labels a,b,c,d on AB AC AD AE and e...j on BC BD BE CD CE DE.
    env=np.einsum('aefg,behi,cfhj,dgij->abcd',W,W,W,W,optimize='greedy')
    q=W*env; Z=q.sum(); q/=Z
    tets=tc.sphere([])
    assert abs(tc.contract(tets,W)/(Z/7**10)-1)<1.e-12
    p=W/W.sum()
    col,k2=tc.labels()
    return dict(local=float(np.sum(p*k2)),coupled=float(np.sum(q*k2)),collisions=float(q[col>0].sum()),
                TV_from_local=float(np.abs(p-q).sum()/2),Z=float(Z/7**10))
def main():
    a=one(tc.tensor(1,3,.0298668))
    b=one(tc.tensor(1,None,tc.eta))
    c=one(tc.tensor(1,None,0))
    assert a['collisions']>0 and b['collisions']==0 and b['TV_from_local']>1.e-4 and c['TV_from_local']<1e-12
    return dict(soft=a,hard=b,only=c)
if __name__=='__main__':print(json.dumps(main(),indent=2))
