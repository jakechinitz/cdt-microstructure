import numpy as np
from strength import *
from loops2 import G
rng=np.random.default_rng(11)
q=rng.uniform(-np.pi,np.pi,(60000,4));g=shape(1/3);h=shape(.5)
a=[f(x,q)-f(g,q) for x in (h,)][0];c=f(h,q,(1,3,7,15))-f(g,q,(1,3,7,15));e=f(h,q,(3,5,9,14))-f(g,q,(3,5,9,14));print('three ways of pinning relabelings, change from tick 1/3 to 1/2: %.6f %.6f %.6f'%(a,c,e))
D=np.load('strength.npz');B=D['basis'];M=D['M'];Ml=D['Ml']
w,U=np.linalg.eigh(M);print('power p of the lengths needed: for the five shapes %.3f, for the four %.3f (must be equal to repair it)'%(-w[:5].mean()/np.linalg.eigvalsh(Ml)[:5].mean(),-w[5:].mean()/np.linalg.eigvalsh(Ml)[5:].mean()))
# gravity waves on the most even web. cost per event = beta*(k^2/8)*h^2*vol + h F h/2 , beta=b N/A11, volume 1
g=shape(1/np.sqrt(15));A11=.5*np.sqrt(area2(1,2,g));link=np.sqrt(g[0,0]);print('most even web: link^2 %.3f, five equal steps:'%g[0,0],np.round([g[0,0],g[1,1],bit(15)@g@bit(15)],3),' smallest triangle %.3f'%A11)
P=np.array(B).reshape(9,16)                                    # traceless shapes, orthonormal
for p in (0,.3127,-.171,.5,1.):
    F=P.T@(M+p*Ml)@P;m=[]
    for _ in range(4000):
        k=rng.normal(size=4);k/=np.linalg.norm(k);Q=np.linalg.svd(k[None])[2][1:]
        tt=[];
        for i in range(3):
            for j in range(i+1,3):tt.append((np.outer(Q[i],Q[j])+np.outer(Q[j],Q[i]))/np.sqrt(2))
        tt+= [(np.outer(Q[0],Q[0])-np.outer(Q[1],Q[1]))/np.sqrt(2),(np.outer(Q[0],Q[0])+np.outer(Q[1],Q[1])-2*np.outer(Q[2],Q[2]))/np.sqrt(6)]
        T=np.array(tt).reshape(5,16);R=np.array([(np.outer(k,x)+np.outer(x,k)).ravel() for x in Q])
        Fe=T@F@T.T-T@F@R.T@np.linalg.pinv(R@F@R.T)@R@F@T.T;m.append(np.linalg.eigvalsh(Fe))
        if _==0:naive=[]
        naive.append(np.linalg.eigvalsh(T@F@T.T))
    m=np.array(m);naive=np.array(naive);s=np.abs(naive).max();beta1=b/A11
    print('p %.3f: cost of a gravity wave that does not fade: %.3f .. %.3f, typical size %.3f ; share of waves with negative cost %.0f%%'%(p,naive.min(),naive.max(),np.sqrt(np.mean(naive**2)),100*np.mean(naive<0)))
    for nm,x in (('typical',np.sqrt(np.mean(naive**2))),('worst',s)):
        k2=4*x/beta1;print('     %s: equals Einstein\'s cost at wavelength %.2f * sqrt(N) links'%(nm,2*np.pi/np.sqrt(k2)/link))
