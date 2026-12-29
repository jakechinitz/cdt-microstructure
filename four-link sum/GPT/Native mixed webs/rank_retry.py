from open_rank import *
from scipy import optimize
from unittest.mock import patch
milp=optimize.milp
def feas(c,**kw):
    kw['options']={'time_limit':5,'node_limit':200}
    return milp(np.zeros_like(c),**kw)
if __name__=='__main__':
    for S,r,cut in [((1,3),.88,2.16),((1,3,4),.88,2.16),((1,3),1.02,2.27)]:
        w=Free(S,3.4);P=w.pieces()
        with patch.object(optimize,'milp',feas):Q=fill(w,P,r,cut,maxsp=4.1,limit=5)
        if not Q:continue
        z=check(w,P,Q);old=sorted(set(P)-set(Q));new=sorted(set(Q)-set(P))
        W=Free(S,4.);A=W.pieces();B=apply(W,A,w,old,new)
        if B:
            z2=check(W,A,B)
            print('PASS',S,z['cost'],z2['cost'],flush=True)
            with open('rank_witness.json','x') as out:json.dump(dict(S=S,old=old,new=new,small=z,wide=z2),out)
            break
