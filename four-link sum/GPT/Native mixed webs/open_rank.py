from ports import *
from transplant import apply
class Free(Patch):
    def __init__(self,S,R):
        self.S=set(S)|{0}
        Web.__init__(self,[(i,[O]) for i in range(4) if any(q>>i&1 for q in S)],R,bounds=[O])
def check(w,P,Q):
    z=analyze(w,P,Q)
    assert all(any(i in p for p in Q) for i,(u,v) in enumerate(w.id) if any(v))
    return z
if __name__=='__main__':
    with open('open_rank.jsonl','x') as out:
        for S in [(1,3),(1,3,4),(1,2,5),(1,3,4,8),(1,3,5),(1,2,3,4,7),(1,2,3,4,5,7)]:
            w=Free(S,3.4);P=w.pieces();a,b=w.isok(P)
            print(S,[pat(w,i) for i,(_,t) in enumerate(w.id) if any(t)],int((~(a&b)).sum()),flush=True)
            if (a&b).all(): Q=P
            else:
                with contextlib.redirect_stdout(io.StringIO()):Q=fill(w,P,.75,1.95,maxsp=4.1,limit=3)
            if not Q:continue
            z=check(w,P,Q);old=sorted(set(P)-set(Q));new=sorted(set(Q)-set(P))
            W=Free(S,4.);A=W.pieces();B=apply(W,A,w,old,new)
            if B:
                z2=check(W,A,B)
                print('PASS',S,z['cost'],z2['cost'],flush=True)
                out.write(json.dumps(dict(S=S,old=old,new=new,small=z,wide=z2))+'\n');out.flush()
                break
