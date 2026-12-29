"""Use the same candidate geometry but ask only for feasibility."""
from transplant import *
import scipy.optimize as opt
from unittest.mock import patch
solve=opt.milp
def find(obj,**kwargs):
    kwargs['options']={'time_limit':12,'node_limit':300}
    return solve(np.zeros_like(obj),**kwargs)
if __name__=='__main__':
    S=(1,2,3);w=Patch(S,3.4);P=w.pieces()
    for cut in [2.16,2.32,2.45]:
        with patch.object(opt,'milp',find):
            Q=fill(w,P,.88,cut,maxsp=3.7)
        if not Q:continue
        z=analyze(w,P,Q)
        old,new=sorted(set(P)-set(Q)),sorted(set(Q)-set(P))
        large=Patch(S,4.);A=large.pieces();B=apply(large,A,w,old,new)
        z2=analyze(large,A,B) if B else None
        print(z,z2,flush=True)
        with open('pair.json','x') as out:json.dump(dict(S=S,R=3.4,old=old,new=new,stats=z,wide=z2),out)
        break
