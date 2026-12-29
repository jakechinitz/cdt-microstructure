import numpy as np,sys,csv
from scipy.stats import rankdata,norm
from pathlib import Path
from launch import fname
ts=[512,1024,2048,4096,8192];starts=[0,3,6]
def rh(z):
    within=np.var(z,axis=1,ddof=1).mean()
    return np.sqrt((z.shape[1]-1)/z.shape[1]+z.mean(1).var(ddof=1)/within) if within else np.inf
def rhat(z):
    def ranks(x):return norm.ppf((rankdata(x).reshape(x.shape)-.375)/(x.size+.25))
    a=np.concatenate(np.split(z,2,axis=1),axis=0)
    return max(rh(ranks(a)),rh(ranks(np.abs(a-np.median(a)))))
def data(t,s,b):
    return np.genfromtxt(fname(t,s,b)+'.csv',delimiter=',',names=True,ndmin=1)
def stats(b,vols,save=False):
    rec=[];sc=[];fields=['N4','share','density','distance']
    for t in vols:
        d=np.array([data(t,s,b) for s in starts])
        cut=(d.shape[1]-1)//4
        y=d[:,-2*cut:]
        r={k:rhat(y[k]) for k in fields}
        print(t,'R',*[f'{r[k]:.2f}' for k in fields],flush=True)
        sc.append(dict(target=t,**r))
        for i,s in enumerate(starts):
            j=y[i];a={k:np.mean(j[k]) for k in fields}
            z=dict(target=t,start=s,**a,shareQ3=j['share'][:cut].mean(),shareQ4=j['share'][cut:].mean(),distanceQ3=j['distance'][:cut].mean(),distanceQ4=j['distance'][cut:].mean(),peak=j['peak'].mean(),topIDs=len(set(j['top'])),minshare=j['share'].min(),maxshare=j['share'].max(),pass_fraction=(j['share']<.05).mean(),accepted=d[i,-1]['accepted']/d[i,-1]['sweep']/t)
            print(' ',s, 'N%.0f peak %.2f%%->%.2f%% d%.2f->%.2f n0/v %.3f under5 %.2f top %d'%(a['N4'],100*z['shareQ3'],100*z['shareQ4'],z['distanceQ3'],z['distanceQ4'],z['density'],z['pass_fraction'],z['topIDs']))
            rec.append(z)
    if len(vols)>=3:
        for s in starts+['all']:
            m=[z for z in rec if s=='all' or z['start']==s]
            v,d=([np.mean([z[k] for z in m if z['target']==t]) for t in vols] for k in ('N4','distance'))
            slope=np.polyfit(np.log(v),np.log(d),1)[0]
            print('start',s,'beta %.4f d %.3f'%(slope,1/slope))
    if save:
        for pref,rows in [('summary',rec),('rhat',sc)]:
            with open(f'{pref}_b{b}.csv','x',newline='') as f:
                w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':stats(int(sys.argv[1]),list(map(int,sys.argv[2:])) or ts,True)
