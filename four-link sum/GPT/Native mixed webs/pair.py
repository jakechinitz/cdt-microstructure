from transplant import *
if __name__=='__main__':
    S=(1,2,3); w=Patch(S,3.4);P=w.pieces()
    for r in [.68,.88,1.06,1.17]:
        Q=fill(w,P,r,2.45,maxsp=3.7,limit=6)
        if not Q:continue
        z=analyze(w,P,Q);print(z,flush=True)
        old,new=sorted(set(P)-set(Q)),sorted(set(Q)-set(P))
        large=Patch(S,4.);A=large.pieces();B=apply(large,A,w,old,new)
        z2=analyze(large,A,B) if B else None
        print(z2,flush=True)
        with open('pair.json','x') as out:json.dump(dict(S=S,R=3.4,old=old,new=new,stats=z,wide=z2),out)
        break
