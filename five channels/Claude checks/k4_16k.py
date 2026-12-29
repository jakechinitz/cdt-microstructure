import json,os,numpy as np
p=os.path.expanduser('~/mnt/ordinary5_Fresh16k01/discard/profiles.jsonl')
k=[];c=[]
for l in open(p):
    r=json.loads(l)
    if r['sweeps']>10000:
        for x in r['counts']:k.append(r['k4']);c.append(x)
k=np.array(k);c=np.array(c,float);e=k[:,None]+.002*(c[:,:,0]-16000);q=c[:,:,1]/c[:,:,0]
for n in(7,14):
    b=np.array([x.mean(0) for x in np.array_split(e,n)]);print(n,'implied k4 per web',b.mean(0).round(5),'se',(b.std(0,ddof=1)/n**.5).round(5),'pooled %.5f se %.5f'%(b.mean(),b.mean(1).std(ddof=1)/n**.5))
b=np.array([x.mean(0) for x in np.array_split(q,7)]);print('N32/N41 per 10k block');print(b.round(3).T)
print('halves k4',[x.mean().round(5) for x in np.array_split(e,2)])
