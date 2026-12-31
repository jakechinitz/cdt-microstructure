import json,numpy as np,sys
f=sys.argv[1]
X=[json.loads(l) for l in open(f+'.jsonl',encoding='utf-8-sig')]
arms=sorted(set(x['arm'] for x in X[0]['data']))
keys=['sec','broad','profile','peak','core','lost','sp','tm']
a=np.array([[[next(t for t in x['data'] if t['arm']==k)[key] for key in keys] for k in arms] for x in sorted(X,key=lambda x:(x['web'],x['round']))])
r=np.random.default_rng(251230)
n=[sum(x['web']==j for x in X)for j in [1,2]]
idx=np.c_[r.integers(0,n[0],(5000,n[0])),r.integers(n[0],sum(n),(5000,n[1]))]
m=np.concatenate((a.mean(0)[None],a[idx].mean(1)))
print(f,n,'web samples, seconds and moves per trial',keys)
for j,k in enumerate(arms):print(k,m[0,j].round(4))
def report(v):
 lo,hi=np.quantile(v[1:],[.025,.975])
 return '%.2f [%.2f,%.2f]'%(v[0],lo,hi)
for j,k in enumerate(arms):
 if k=='H':continue
 i=arms.index('H' if k=='F' else 'F')
 print(k,'vs',arms[i], 'speed',report(m[:,i,0]/m[:,j,0]),'broad/profile/peak/core',*[report(m[:,j,u]*m[:,i,0]/(m[:,i,u]*m[:,j,0]))for u in range(1,5)])
 for start in [a[:n[0]],a[n[0]:]]:
    x=start.mean(axis=0)
    print('  ',(x[j,1:5]*x[i,0]/(x[i,1:5]*x[j,0])).round(3))
