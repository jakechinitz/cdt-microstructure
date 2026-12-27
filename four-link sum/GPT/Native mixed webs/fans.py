from native import *
def fans(w,P,x,y):
    star=[p for p in P if x in p and y in p]
    outer=set(P)-set(star)
    link=set(sum(star,()))-{x,y}
    for i in sorted(link):
        Q=[tuple(sorted((j,i)+tuple(k for k in p if k not in (x,y)))) for j in (x,y) for p in star if i not in p]
        if not Q or min(abs(det(w.X,Q)))<1e-9:continue
        dv=abs(abs(det(w.X,Q)).sum()-abs(det(w.X,star)).sum())/24
        a,b=w.isok(Q)
        yield i,(~a).sum(),(~b).sum(),dv,sorted(outer|set(Q))
if __name__=='__main__':
    for n in [3,4]:
        w=build(range(n));P=w.pieces()
        for i,be,bl,dv,Q in fans(w,P,w.ix[O,O],w.ix[(1,)*4,O]):
            print(n,w.id[i],be,bl,round(dv,8),flush=True)
            if be+bl==0 and dv<1.e-8:
                print(verify(w,P,Q)['cost']); break
