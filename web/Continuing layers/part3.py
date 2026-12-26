import sys
from multi import *
import cont
src=open('cost2.py').read();a=src.index('def bend2');b=src.index("if __name__");exec(src[a:b].replace("g=np.linspace(-.5,.5,5);pt=np.array([(.5,c[0]+a,c[1]+b,c[2]+e_) for c in cells for a in g for b in g for e_ in g])@E","pt=np.array(cells,float)@E"))
def go(nm,patches,R=3.3):
    w=Web(patches,R);P=w.pieces();a,b=w.isok(P);n=len(w.id)-len({v for v,r in w.id})
    ids=w.id;w.id=[tuple(v[f]+r[f]/(w.H[v,f]+1) for f in range(4)) for v,r in ids];V=cont.volume(w,P);w.id=ids
    G=np.nonzero(w.rad<w.R-2.1)[0];us=[u for f,c in patches for u in c];S=bend2(w,P,us,0)[0] if a.all() else np.nan
    print('%s: new events %d | impossible %d %d of %d | in %d out %d | cost %.2f | space at 0.5..:'%(nm,n,(~a).sum(),(~b).sum(),len(P),max(len(w.pv[i]) for i in G),max(len(w.nb[i]) for i in G),S),np.round(V[(cont.T>0)&(cont.T<15)],2).tolist(),'%.0fs'%(time.time()-t0),flush=True)
L=9;A=(0,[(0,(s+2)//3,(s+1)//3,s//3) for s in range(L)])
go('one thread (check, 1.273)',[A]);go('two threads piled, same direction',[A,A])
B=(1,[((s)//3,0,(s+2)//3,(s+1)//3) for s in range(L)]);go('second direction, sharing events',[A,B])
W=(0,[(0,)+c for c in itertools.product(range(7),repeat=3) if max(c)-min(c)<=1 and sum(c)<L]);go('ribbon',[W]);go('ribbon with a thread piled on it',[W,A])
