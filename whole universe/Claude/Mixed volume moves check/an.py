import numpy as np
r=np.random.default_rng(1);d={}
for s in['thin','spread','contactA','contactB']:
    for m in(0,2):
        x=[l.split(',') for l in open('X_%s_%d.csv'%(s,m)) if l[0]=='M'];d[s,m]=np.array([[float(q[4]),float(q[6])-float(q[5]),float(q[7])] for q in x])
    a,b=d[s,0],d[s,2];f=lambda z:(z[:,1]**2).sum()/z[:,0].sum()
    print('%-9s secs %.2f %.2f | rms change of A %.3f %.3f | rate ratio %.2f | spread-only ratio %.2f | per sweep %.2f'%(s,a[:,0].mean(),b[:,0].mean(),(a[:,1]**2).mean()**.5,(b[:,1]**2).mean()**.5,f(b)/f(a),b[:,1].var()/b[:,0].mean()/(a[:,1].var()/a[:,0].mean()),(b[:,1]**2).mean()/(a[:,1]**2).mean()))
def pool(k,pick,col):
    n=t=0
    for s in['thin','spread','contactA','contactB']:
        z=d[s,k];z=z[pick(len(z))];n+=(z[:,1]**2 if col==0 else z[:,2]).sum();t+=z[:,0].sum()
    return n/t
for col,name in((0,'A'),(1,'whole profile')):
    al=lambda n:np.arange(n);bs=lambda n:r.integers(0,n,n)
    B=[pool(2,bs,col)/pool(0,bs,col) for _ in range(4000)]
    print(name,'pooled ratio mixed/ordinary per second %.2f, 95%% range %.2f to %.2f'%(pool(2,al,col)/pool(0,al,col),*np.percentile(B,[2.5,97.5])))
