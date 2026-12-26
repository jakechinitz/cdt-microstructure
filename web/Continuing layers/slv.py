import sys
from run import *
import solve
def go(nm,patches,r,tl=100,R=3.4):
    w=Web(patches,R);P=w.pieces();a,b=w.isok(P);print('%s: impossible %d / %d'%(nm,(~a).sum(),(~b).sum()),end=' | ',flush=True);Q,i=solve.fix(w,P,r,tl);print(i,end='',flush=True)
    if Q:
        a,b=w.isok(Q);cn=collections.Counter()
        for l in solve.walls(w.X,Q):
            for u,g_ in l: cn[u,g_]+=1
        bw=sum(1 for (u,g_) in cn if (w.rad[list(u)]<w.R-2.1).all() and not(cn[u,1]==1 and cn[u,-1]==1));ed={q for p in Q for q in itertools.combinations(p,2)};g=w.rad<w.R-2.1;mis=sum((min(i,j),max(i,j)) not in ed for (i,f),j in w.out.items() if j is not None and g[i] and w.rad[j]<w.R-1.4)
        print(' | AFTER impossible %d / %d, bad walls %d, not joined %d, volume change %.1e, cost %.2f'%((~a).sum(),(~b).sum(),bw,mis,abs(solve.orient(w.X,Q)).sum()-abs(solve.orient(w.X,P)).sum(),bend2(w,Q,[u for f,c in patches for u in c],0)[0]),end='')
    print('  %.0fs'%(time.time()-t0),flush=True);return Q is not None
if __name__=='__main__':
    c={'one':('two families at one event',[sq(0,1),sq(1,1)]),'double':('same place twice',[sq(0,1),sq(0,1)]),'cross':('two families 2x2x2 crossing',[sq(0,2),sq(1,2)]),'mid':('two families through the middle',[sq(0,2),sq(1,2,(-1,0,0,0))]),'three':('three families at one event',[sq(0,1),sq(1,1),sq(2,1)])}
    for z in sys.argv[1:]:
        k,r=z.split(',');go(*c[k],float(r))
