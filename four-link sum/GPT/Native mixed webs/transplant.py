from ideals import *
def apply(w,P,small,old,new):
    def remap(T):
        return {tuple(sorted(w.ix[small.id[i]] for i in p)) for p in T}
    a,b=remap(old),remap(new)
    if not a.issubset(set(P)) or b&set(P):return None
    return sorted(set(P)-a|b)
if __name__=='__main__':
    raw=[json.loads(l) for l in open('witnesses.jsonl') if l.endswith('\n')]
    with open('transfers.jsonl','x') as out:
        for S in [(1,2,3,4),(1,2,3,4,5),(1,2,4),(1,2,4,8)]:
            w=Patch(S,4.);P=w.pieces()
            cert=[]
            for R,A,old,new in raw:
                if tuple(A)!=S:continue
                Q=apply(w,P,Patch(S,R),old,new)
                if Q is None:print(S,R,'different initial stars');continue
                z=analyze(w,P,Q)
                B,L,h=measures(w,Q)
                cert.append((B,L,h))
                print(S,R,z['cost'],z['volume'],len(Q),flush=True)
                out.write(json.dumps(dict(S=S,source=R,R=4.,old=sorted(set(P)-set(Q)),new=sorted(set(Q)-set(P)),stats=z))+'\n');out.flush()
            if len(cert)==2:
                assert cert[0][:2]==cert[1][:2]
                print('same oriented exterior and metric',S,flush=True)
