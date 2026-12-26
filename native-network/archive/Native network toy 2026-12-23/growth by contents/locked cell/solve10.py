import pickle,sys,os;sys.argv=['x'];os.chdir('/tmp/exact');sys.path[:0]=['/tmp/point','/tmp/patch','/tmp/exact']
from pt import *
import numpy as np
from scipy.optimize import linprog
f0,cls,mv,up,ent=pickle.load(open('/tmp/lock/small.pkl','rb'))
R=[l.split() for l in open('/tmp/exact/g2x2x2')]
def info(s): P,t=points(s);q={p:2-t[p]/2 for p in set(P.values())};return P,q
I={c:info(s) for c,s in cls.items()};b={c:sum(I[c][1].values())/2 for c in cls}
print('mine: (bend, busiest, swaps)',sorted((b[c],max(4-2*x for x in I[c][1].values()),len(mv[c])) for c in cls));print('list: ',sorted((float(r[1]),int(r[3])*2/5,int(r[4])) for r in R))
ids=['flat']+list(cls)+sorted({u[2] for L in up.values() for u in L});ix={c:i for i,c in enumerate(ids)};n26=len(cls);e0=list(ent)[0]
def rows(t,h,sgn,down):
    A=[];lab=[]
    P,q=info(f0);
    A.append(np.zeros(len(ids)));A[-1][0]=1;A[-1][ix[e0]]=-1;lab.append('flat')  # every joining from flat leads to the same web
    for c,s in cls.items():
        P,q=I[c];pts=sorted(q);D={p:np.zeros(len(ids)) for p in pts}
        for p in pts: D[p][ix[c]]-=.26893/2*q[p]
        for m,d in mv[c]:
            F=facepts(P,s,(m[0],m[1]))|facepts(P,s,(m[2],m[3]))
            for p in F: D[p][ix[c]]+=t/len(F);D[p][ix[d]]-=t/len(F)
        for k,xk,d in up[c]:
            F=facepts(P,s,k)
            for p in F: D[p][ix[c]]+=sgn*h/3/6;D[p][ix[d]]-=sgn*h/3/6
        if c==e0: # the way back to flat, on the 6 seam points or on all 20 pocket points
            s0=ENTRY;Pc=I[c][0];pk=set().union(*[{Pc[x] for x in Pc if (x[0],x[1]) in ((0,a),(1,a)) } for a in range(8,13)]);seam={p for p in pk if any(Pc[x]==p and x[1]<8 for x in Pc)}
            assert len(pk)==20 and len(seam)==6,(len(pk),len(seam))
            F=seam if down=='seam' else pk
            for p in F: D[p][ix[c]]+=sgn*h/len(F);D[p][0]-=sgn*h/len(F)
        for p in pts: A.append(D[p]);lab.append(c)
    return np.array(A)
ENTRY=cls[e0]
print('unknowns: 1 flat, %d of 26 cells, %d of 36 cells'%(n26,len(ids)-1-n26))
for sgn,name in ((-1,'growth opposite to ripples'),(1,'growth same sign as ripples (control)')):
    print(name)
    for down in ('seam','all'):
        for h in (.05,.1,.2,.5,1.):
            A=np.unique(np.round(rows(.514,h,sgn,down),13),axis=0);sv=np.linalg.svd(A,compute_uv=False);rk=(sv>1e-9).sum();x,res,_,_=np.linalg.lstsq(A[:,1:],-A[:,0],rcond=1e-11);r=abs(A[:,1:]@x+A[:,0]).max()
            out='different equations %d, rank %d of %d unknowns, misfit with flat = 1: %.1e'%(len(A),rk,len(ids),r)
            if r<1e-8:
                n=len(ids);c=np.zeros(n);c[-1]=1;Aeq=np.hstack([A[:,1:],np.zeros((len(A),1))]);G=np.vstack([np.hstack([np.eye(n-1),-np.ones((n-1,1))]),np.hstack([-np.eye(n-1),-np.ones((n-1,1))])]);l=linprog(c,A_ub=G,b_ub=np.zeros(2*n-2),A_eq=Aeq,b_eq=-A[:,0],bounds=[(None,None)]*n,method='highs');z=l.x;out+=' | smallest possible largest amplitude %.3f (26-cell %.3f, 36-cell %.3f)'%(l.fun,abs(z[:n26]).max(),abs(z[n26:-1]).max())
            print('  h %.2f way back on %-4s: %s'%(h,down,out))
