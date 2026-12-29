import json,glob,subprocess,os,numpy as np
def fw(v):
    v=np.array(v,float);K=len(v);v=v-np.median(np.sort(v)[:max(1,K//5)]);h=v.max()/2;p=int(v.argmax());s=0.
    for d in(1,-1):
        k=0
        while v[(p+d*(k+1))%K]>=h and k<K-1:k+=1
        x,y=v[(p+d*k)%K],v[(p+d*(k+1))%K];s+=k+(x-h)/(x-y)
    return s
R=os.path.expanduser('~/mnt/large_volume_2026-12-08/runs/')
for n in 'C40 C27 C21 C15 R64 M64 H1 H2 H3 H4'.split():
    f=R+n+'/profile.jsonl'
    if not os.path.exists(f):print(n,'no file');continue
    r=[]
    for l in subprocess.run(['tail','-c','30000000',f],capture_output=True,text=True).stdout.splitlines()[1:]:
        try:r.append(json.loads(l))
        except Exception:pass
    r=r[::max(1,len(r)//400)];N=np.mean([a['n41']+a['n32'] for a in r]);w=[]
    for a in r:
        p=np.array(a['prof'],float);p=(np.roll(p,1)+p+np.roll(p,-1))/3;w.append(fw(p))
    print(n,'sweeps %d-%d'%(r[0]['sw'],r[-1]['sw']),'N4 %.0f'%N,'width %.2f sd %.2f'%(np.mean(w),np.std(w)),'width/N4^.25 %.3f'%(np.mean(w)/N**.25),'busiest %.2f%%'%(100*np.mean([a['maxdeg'] for a in r])/N))
H=os.path.expanduser('~/lr/Boundary growth 2026-12-25/Volume transfer/')
for lab,ps in(('new 1024',['r/thin','r/spread','r/contactA','r/contactB']),('new 2048',['b/even2048','b/hump2048'])):
    for p in ps:
        r=np.array([list(map(float,l.split(','))) for f in sorted(glob.glob(H+p+'_*.vol')) for l in open(f) if l.strip()]);r=r[len(r)//3:];N=r[:,1].mean();w=[fw(x) for x in r[::5,5:15]]
        print(lab,p,'width %.2f'%np.mean(w),'width/N4^.25 %.3f'%(np.mean(w)/N**.25),'busiest %.1f%%'%(100*(r[:,4]/r[:,1]).mean()))
