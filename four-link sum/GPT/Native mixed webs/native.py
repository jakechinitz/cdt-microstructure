from pathlib import Path
import sys,collections,itertools,math,csv,contextlib,io,time
import numpy as np
src=Path(__file__).resolve().parents[1]/'Valley test'
sys.path.insert(0,str(src))
from multi import Web,e,n3,E,eigs
from corner import audit
from fill import fill,verify,faces,det
from audit_pair import measures
from itertools import combinations as comb
O=(0,0,0,0)
def build(d,R=3.4,anchor=O):
    return Web([(i,[anchor]) for i in d],R,missing_corner=True)
def info(w,P):
    a,b=w.isok(P)
    print('invalid',(~a).sum(),(~b).sum())
    for j in np.where(~(a&b))[0][:2]:
        p=P[j]
        print('problem',[(w.id[i],int(w.tick[i])) for i in p])
        d=np.array([[[w.sp(i,k) if i!=k else 0 for k in p] for i in p]])
        print(np.round(d[0],6),eigs(d,w.tick[np.array([p])]))
if __name__=='__main__':
    for n in [1,2,3,4]:
        w=build(range(n));P=w.pieces()
        print(n,audit(w,P))
        info(w,P)
