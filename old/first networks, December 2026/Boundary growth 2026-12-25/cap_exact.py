from capped import *
from itertools import product
from collections import Counter
from scipy.special import logsumexp
V,G,F,cap,B=data(3)
G=G[:8,:8];V=V[:8];F=F[:8]
N,P=kernel(G,F)
for mult,frac in [(4,.14),(13,.055)]:
    M=mult*V[4]+2*cap
    s=frac*M
    rows=[]
    for n in range(2,11):
        for mid in product(range(4,8),repeat=n-2):
            x=np.array((4,*mid,4))
            e=F[x].sum()+G[x[1:],x[:-1]].sum()+.5*((V[x[:-1]].sum()+2*cap-M)/s)**2
            rows.append([n,x.max(),-e])
    a,b,w=np.array(rows).T
    exact=np.bincount((a*10+b).astype(int),weights=np.exp(w-logsumexp(w)),minlength=110)
    paths,tr,dr=run(np.array([4,5,4]),G,F,V,cap,N,P,M,s,510000,10000,1,25,10,8561+mult)
    approx=np.bincount(tr[:,0].astype(int)*10+paths.max(1),minlength=110)/len(tr)
    tv=abs(exact-approx).sum()/2
    print(mult,len(rows),'joint max-level length TV',tv,'drift',dr,'mean nodes',tr[:,0].mean(),a@np.exp(w-logsumexp(w)),flush=True)
    assert tv<.012 and dr<1e-6
