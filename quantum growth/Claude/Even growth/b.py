import sys,os;os.chdir('../../../web/Continuing layers');sys.path.insert(0,'.')
from multi import *
import cont,warnings;warnings.filterwarnings('ignore')
L=10;a=[(0,(s+2)//3,(s+1)//3,s//3) for s in range(L)];sh=lambda c,d:[tuple(np.add(x,(0,)+d)) for x in c]
def go(nm,patches,n,R=3.2):
    w=Web(patches,R);P=w.pieces();A,B=w.isok(P);bad=(~(A&B)).sum();ids=w.id;w.id=[tuple(v[f]+r[f]/(w.H[v,f]+1) for f in range(4)) for v,r in ids];V=cont.volume(w,P);t=cont.T;x=[V[t==T+.5][0] for T in range(3,7)]
    print('%-34s units a tick %d | impossible %d of %d | space %s | per unit %.3f  %.0fs'%(nm,n,bad,len(P),np.round(x,3).tolist(),np.mean(x)/n,time.time()-t0),flush=True)
go('one thread',[(0,a)],1)
b=sh(a,(1,-1,0));assert not set(a)&set(b);go('two side by side',[(0,a+b)],2)
go('two far apart',[(0,a+sh(a,(3,-3,0)))],2)
go('two piled',[(0,a),(0,a)],2)
c=sh(a,(0,1,-1));go('three side by side',[(0,a+b+c)],3);go('three piled',[(0,a)]*3,3)
