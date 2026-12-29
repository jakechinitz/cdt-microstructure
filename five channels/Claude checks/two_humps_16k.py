import json,os,numpy as np
H=os.path.expanduser('~/mnt/');T=[];A=[];o=0
for p in('ordinary5_Fresh16k01/discard','ordinary5_Fresh16kFrozen01/measurement'):
    for l in open(H+p+'/profiles.jsonl'):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']%40==0:T.append(o+r['sweeps']);A.append([x['V'] for x in r['slots']])
    o=80000
T=np.array(T);A=np.array(A,float)
print('last',T[-1]-80000)
for b in range(40000,T[-1],5000):
    m=A[(T>b)&(T<=b+5000)].mean(0);v=m[0]
    a=v[8:26].sum();c=v[30:40].sum()+v[:8].sum();u=m[1]
    print('%6d web1 hump A (8-25) %5d  hump B (30-7) %5d  lead %+5d | gap mins %d %d | web2 main(34-15) %5d rest %5d'%(b-80000,a,c,a-c,v[5:11].min(),v[24:36].min(),u[34:].sum()+u[:16].sum(),u[16:34].sum()))
d=A[:,0,8:26].sum(1);x=d[T>80000];
for lag in(25,125,250):print('typical change in A over',lag*40,'sweeps: %.0f'%np.std(x[lag:]-x[:-lag]),'mean %+.0f'%np.mean(x[lag:]-x[:-lag]))
