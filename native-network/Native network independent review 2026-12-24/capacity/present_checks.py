"""Independent checks for intermediate-state collisions and uniform layer reduction."""
from present_graph import *
def check():
    ins=seed()
    # At j=19 the wider assembly can leave two nonadjacent holes.
    # Compare them with every legal two-cut swap state of matching size.
    hubs=set();late=[];narrow=0
    for u,v,n,cu,cv,c,E,old,new in representatives():
        if new:hubs.add(canon(E,n,[])[0]);continue
        if n>=30:continue
        layer=ins(n,next(iter(old)))
        rim=layer[2]
        for e in layer[3]:
            assert {e[0],e[2]}&{layer[4][0][0],layer[4][0][2]}
            narrow+=1
        for e in rim:
            state=E.union(*layer[:4])-{e}
            late.append(canon(state,n+10,[])[0])
    assert len(hubs)==2938 and not hubs.intersection(late)
    print('broader layer two-hole sample (all applicable)',len(late),'narrow adjacent',narrow,'swap hubs',len(hubs),'intersections',0)
    # Explicit subset orbits on a donor attached at the first joined web.
    # Compare the full partial-web quotient to its radial restriction.
    u,v,n,cu,cv,c,E,old,_=next(r for r in representatives() if r[0]==1 and r[1]==20)
    seg=ins(n,next(iter(old)))
    # Drop cells before their first link. For a nonempty active graph all
    # remaining indices are densely re-numbered for the frame test.
    def actual(S,marks):
        verts=sorted({a for e in S for a in (e[0],e[2])})
        ids={v:i for i,v in enumerate(verts)}
        conv=lambda e:(ids[e[0]],e[1],ids[e[2]],e[3])
        return canon([conv(e) for e in S],len(ids),[conv(e) for e in marks])
    codes={};orders=[];level=[];mass=Counter();hops={};base0=E
    B=0
    for layer in seg[:-1]:
        nodes={}
        for mask in range(1<<len(layer)):
            present=[e for i,e in enumerate(layer) if mask>>i&1]
            k=B+len(present)
            code,order,marks=actual(base0.union(present),present)
            if code not in codes:
                codes[code]=len(orders);orders.append(order);level.append(k)
            i=codes[code];nodes[mask]=i
            assert orders[i]==order and level[i]==k
            if mask or B==0:mass[i]+=1
            for a,e in enumerate(present):
                mark,st=marks[a]
                j=nodes[mask^(1<<layer.index(e))]
                assert hops.setdefault((i,mark),(j,st))==(j,st)
        B+=len(layer);base0=base0.union(layer)
    N=len(orders)
    H=np.zeros((N,N));R=np.zeros((N,21))
    for (i,m),(j,t) in hops.items():
        H[i,j]+=math.sqrt(orders[i]*orders[j])/t
    H+=H.T
    for i,k in enumerate(level):
        assert mass[i]*orders[i]==c
        R[i,k]=np.sqrt(mass[i])
    R/=np.linalg.norm(R,axis=0)
    w=np.array([np.sqrt(j*(len(l)+1-j)) for l in seg[:-1] for j in range(1,len(l)+1)])
    err=np.max(abs(H@R-R@(np.diag(w,1)+np.diag(w,-1))))
    assert err<1e-12
    print('class 1 to 20 donor assembly',sum(mass.values()),'masks',N,'classes',len(hops),'incidences, reduction residual',err)
if __name__=='__main__':check()
