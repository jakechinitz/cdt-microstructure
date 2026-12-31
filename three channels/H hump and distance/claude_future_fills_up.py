# How soon does the forward reach of one piece cover the whole next layers? 32k calm and stuttering webs, small.
import numpy as np,glob,os
H=os.path.expanduser('~/mnt/');rng=np.random.default_rng(4);x=sorted(glob.glob(H+'ordinary3_Opposite32k01/paths/block_*'))[-1]
for j,n in enumerate(('LowA','LowB','HighA','HighB')):
    z=np.load(x+'/%d.npz'%j);P=z['p'][:,1:6].astype(int);T=z['v'][:,1]%40;t=T[P];lay=np.where(t.max(1)-t.min(1)>1,t.max(1),t.min(1));c=np.bincount(lay,minlength=40);low=(t==lay[:,None])
    ok=np.where((c[lay]>=.8*c.max())&(c[(lay+5)%40]>.2*c.max()))[0];F=[]
    for g in rng.choice(ok,60,replace=False):
        s=lay[g];on=np.zeros(len(T),bool);on[P[g][~low[g]]]=True;f=[]
        for k in range(1,6):
            m=np.where(lay==(s+k)%40)[0];hit=(on[P[m]]&low[m]).any(1);f.append(hit.mean());on=np.zeros(len(T),bool);q=P[m[hit]];on[q[~low[m[hit]]]]=True
        F.append(f)
    print(n,'share of layer +1..+5 reached (median)',np.round(np.median(F,0),2),'least lucky tenth',np.round(np.quantile(F,.1,0),2))
