import json,os,numpy as np
R=[]
for l in open(os.path.expanduser('~/mnt/ordinary5_Grown32k01/measurement/profiles.jsonl')):
    if not l.endswith('\n'):break
    r=json.loads(l)
    if r['sweeps']%200==0:R.append([x['V'] for x in r['slots']])
A=np.array(R,float);print(len(A),'frames, sweeps to',200*len(A),'| cosine width w only, no gravity number');i=np.arange(40.)
for lab,B in(('32k',A),):
  for j in(0,1):
    P=[]
    for v in B[:,j]/2:
        c=int(round(np.angle((v*np.exp(2j*np.pi*np.arange(40)/40)).sum())/(2*np.pi)*40));P.append(np.roll(v,20-c))
    m=np.mean(P,0);best=None
    for w in np.arange(3,12.5,.05):
        for c in np.arange(17,23,.1):
            x=(i-c)/w;s=abs(x)<np.pi/2;g=np.where(s,np.cos(np.clip(x,-1.5708,1.5708))**3,0);bg=np.where(s,0,5.);A0=(g*m).sum()/(g*g).sum();e=((m-A0*g-bg)**2).mean()
            if best is None or e<best[0]:best=(e,w,c,A0)
    e,w,c,A0=best;print(lab,'web',j+1,'fitted w %.2f, limit 5.0 | hump covers %.0f of 40 layers | rms/peak %.3f | full width half height %.1f'%(w,np.pi*w,e**.5/m.max(),1.309*w));print('   ',' '.join('%d'%q for q in m))
print('target width 9.8 means w =',round(9.8/1.309,2))
