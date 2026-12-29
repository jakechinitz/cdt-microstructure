import json,os,numpy as np
H=os.path.expanduser('~/mnt/');R=[]
for l in open(H+'ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl'):
    if not l.endswith('\n'):break
    r=json.loads(l)
    if r['sweeps']%200==0:R.append((r['sweeps'],[x['nv'] for x in r['slots']],[x['V'] for x in r['slots']]))
T=np.array([r[0] for r in R])
def fw(v):
    v=np.array(v,float)-min(v);q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        c=0
        while c<len(v)-1 and v[(q+s*(c+1))%len(v)]>=h:c+=1
        x,y=v[(q+s*c)%len(v)],v[(q+s*(c+1))%len(v)];t+=c+(x-h)/(x-y)
    return t
def sm(v):return (np.roll(v,1)+np.asarray(v,float)+np.roll(v,-1))/3
for j in(0,1):
    print('web',j+1,'end',T[-1])
    for b in range(100000,200000,10000):
        k=[i for i in range(len(T)) if b<T[i]<=b+10000];nv=np.array([R[i][1][j] for i in k],float);V=np.array([R[i][2][j] for i in k],float);m=V.mean(0)
        raw=np.mean([fw(v) for v in nv]);s=np.mean([fw(sm(v)) for v in nv]);pr=fw(nv.mean(0))
        # rms width of main hump: contiguous region around smoothed peak above 5% of peak
        p=sm(m);q=int(p.argmax());c=[q]
        for d in(1,-1):
            i=1
            while p[(q+d*i)%40]>.12*p[q] and i<20:c.append((q+d*i));i+=1
        c=np.array(sorted(c));w=np.array([m[i%40]-40 for i in c]).clip(0);mu=(w*c).sum()/w.sum();rms=np.sqrt((w*(c-mu)**2).sum()/w.sum())
        print('  %3dk raw %.1f smoothed %.1f 10k-average profile %.1f | main hump holds %.0f%%, rms %.2f, equal-shape width %.1f | profile %s'%(b/1000,raw,s,pr,100*w.sum()/(m-40).clip(0).sum(),rms,rms*1.309/np.sqrt(np.pi**2/12-122/225*0-0.5822) if False else rms*2.0,' '.join('%d'%x for x in np.roll(m,20-q)[6:35]) if b in(100000,190000) else ''))
u=np.linspace(-np.pi/2,np.pi/2,20001);d=np.cos(u)**3;print('cos3: FWHM/rms',2*np.arccos(.5**(1/3))/np.sqrt((d*u*u).sum()/d.sum()))
