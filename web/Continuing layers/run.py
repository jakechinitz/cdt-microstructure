from multi import *
src=open('cost2.py').read();a=src.index('def bend2');b=src.index("if __name__");exec(src[a:b].replace("g=np.linspace(-.5,.5,5);pt=np.array([(.5,c[0]+a,c[1]+b,c[2]+e_) for c in cells for a in g for b in g for e_ in g])@E","pt=np.array(cells,float)@E"))
def test(patches,nm=None,R=3.4,show=True):
    w=Web(patches,R);P=w.pieces();a,b=w.isok(P);g=w.rad<w.R-2.1;ed={q for p in P for q in itertools.combinations(p,2)};mis=sum((min(i,j),max(i,j)) not in ed for (i,f),j in w.out.items() if j is not None and g[i] and w.rad[j]<w.R-1.4)
    G=np.nonzero(g)[0];mi=max(len(w.pv[i]) for i in G);mo=max(len(w.nb[i]) for i in G);S=bend2(w,P,[u for f,c in patches for u in c],0)[0] if a.all() else np.nan
    if show: print('%s | new events %d | impossible imag %d real %d of %d | not joined %d | in %d out %d | cost %.2f  %.0fs'%(nm,len(w.id)-len({v for v,r in w.id}),(~a).sum(),(~b).sum(),len(P),mis,mi,mo,S,time.time()-t0),flush=True)
    return (~a).sum(),(~b).sum(),mis,mi,mo,S
def sq(f,n,at=(0,0,0,0),m=None):
    o=[x for x in range(4) if x!=f];r=[]
    for c in itertools.product(range(n),repeat=3): u=list(at);[u.__setitem__(x,at[x]+q) for x,q in zip(o,c)];r.append(tuple(u))
    return (f,r)
if __name__=='__main__':
    A=sq(0,2);test([A],'one layer 2x2x2 (check)')
    test([A,sq(1,2)],'a. two families crossing');test([A,sq(1,2,(-1,0,0,0))],'a. two families, crossing through the middle')
    test([A,A],'b. same family, doubled on the same place');test([A,sq(0,2,(1,0,0,0))],'b. same family, next layer');test([A,sq(0,2,(2,0,0,0))],'c. same family, gap of one')
    test([sq(0,1),sq(1,1),sq(2,1)],'d. three families at one event');test([sq(0,2),sq(1,2),sq(2,2)],'d. three families, 2x2x2 each',R=3.2)
