import json,os,numpy as np
H=os.path.expanduser('~/mnt/');R=[]
for l in open(H+'ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl'):
    if not l.endswith('\n'):break
    r=json.loads(l)
    if r['sweeps']%200==0:R.append((r['sweeps'],[x['V'] for x in r['slots']],[x['nv'] for x in r['slots']]))
def gap(v,f):
    v=np.array(v,float)-10;b=v<=f*v.max();n=len(v)
    if b.all():return n
    best=c=0
    for x in np.r_[b,b]:
        c=c+1 if x else 0;best=max(best,c)
    return min(best,n)
def fw(v):
    v=np.array(v,float);v-=v.min();q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        m=0
        while m<len(v)-1 and v[(q+s*(m+1))%len(v)]>=h:m+=1
        x,y=v[(q+s*m)%len(v)],v[(q+s*(m+1))%len(v)];t+=m+(x-h)/(x-y)
    return t
T=np.array([r[0] for r in R]);print('now',T[-1])
for j in(0,1):
    print('web',j+1)
    G={f:np.array([gap(r[1][j],f) for r in R]) for f in(.05,.10,.15)}
    W=np.array([fw(r[2][j]) for r in R]);V=np.array([r[1][j] for r in R],float);E=V.sum(1)**2/(V*V).sum(1)
    for b in range(0,T[-1],10000):
        m=(T>b)&(T<=b+10000)
        print('  %3dk pass5%% %.0f%% pass10%% %.0f%% pass15%% %.0f%% median gap5 %d gap10 %d width %.1f eff %.1f peak %d'%(b/1000,100*(G[.05][m]>=8).mean(),100*(G[.10][m]>=8).mean(),100*(G[.15][m]>=8).mean(),np.median(G[.05][m]),np.median(G[.10][m]),W[m].mean(),E[m].mean(),V[m].max(1).mean()))
    s=T>100000;k=s&(G[.05]<8);print('  scored: frames',s.sum(),'fail5',k.sum(),'fail10',(s&(G[.10]<8)).sum(),'width %.2f'%W[s].mean())
    m=T>100000;print('  mean layers',' '.join('%d'%x for x in V[m].mean(0)));print('  last 5k   ',' '.join('%d'%x for x in V[-25:].mean(0)))
    if j and k.any():
        d=(V[k]-10)/(V[k].max(1)-10)[:,None];print('  failing frames: share with layer above 5%:',' '.join('%d'%(100*x) for x in (d>.05).mean(0)))
A=V=None
for t0 in range(60000,int(T[-1]),10000):
    v=np.mean([r[1][0] for r in R if t0<r[0]<=t0+10000],0);a=v[8:26].sum();b=v[30:].sum()+v[:8].sum();print('web1',t0,'A %.0f%%'%(100*a/(a+b)))
