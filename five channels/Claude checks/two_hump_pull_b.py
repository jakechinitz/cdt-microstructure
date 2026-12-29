import re,numpy as np
src=open('two_hump_pull_a.py').read().split("print('lagged variance")[0]
exec(src)
Vh=14000.;D=107.;c=.83
def drift(V1):
    V1=np.clip(V1,400,Vh-400);return -D/2*c/2*(1/np.sqrt(V1)-1/np.sqrt(Vh-V1))
def series(j,lo,hi,t0):
    q=A[:,j];a=[]
    for v in q:
        s=(np.roll(v,1)+v+np.roll(v,-1))/3
        if j==0:g1=4+int(np.argmin(s[4:13]));g2=22+int(np.argmin(s[22:36]));a.append((v[g1:g2]-50).clip(0).sum()/(v-50).clip(0).sum())
        else:a.append((v[lo:hi]-50).clip(0).sum()/(v-50).clip(0).sum())
    a=np.array(a)*Vh;m=T>t0;a=a[m];n=len(a)//100*100;return a[:n].reshape(-1,100).mean(1)
def fit(a):
    dt=4000;dx=np.diff(a);d=np.array([drift(v)*dt for v in a[:-1]]);s2=dx.var();return (d*dx).sum()/(d*d).sum(),np.sqrt(s2/(d*d).sum())
a1=series(0,0,0,40000);a2=series(1,16,34,30000)
print('web1 A in 4k blocks (%):',' '.join('%.0f'%(100*v/Vh) for v in a1))
print('web2 small side (%):',' '.join('%.0f'%(100*v/Vh) for v in a2))
print('strength of pull relative to estimate: web1 %.2f +- %.2f'%fit(a1),'| web2 %.2f +- %.2f'%fit(a2[a2>.08*Vh]) if (a2>.08*Vh).sum()>4 else '')
rng=np.random.default_rng(2);n=4000;dt=500;K=int((T[-1]-40000)/dt)
print('simulated from web1 start, same length: fraction still two humps, and fitted strength among survivors')
for m in(0,.1,.2,.3,.5,1):
    p=np.full(n,a1[0]);al=np.ones(n,bool);path=[p.copy()]
    for i in range(K):
        q=p+m*drift(p)*dt+np.sqrt(D*dt)*rng.normal(size=n);p=np.where(al,q,p);al&=(p>.1*Vh)&(p<.9*Vh);
        if (i+1)%8==0:path.append(p.copy())
    P=np.array(path)[:,al];f=[fit(P[:,k])[0] for k in range(min(300,P.shape[1]))]
    ok=0
    print('  strength %.1f: still two humps %.0f%% | fitted median %.2f (10-90%% %.2f to %.2f)'%(m,100*al.mean(),*(np.percentile(f,[50,10,90]) if len(f)>5 else (np.nan,)*3)))
for m in(.1,.2,.3,.5):
    p=np.full(n,a1[-2:].mean());dead=np.full(n,np.nan);w=np.zeros(n)
    for i in range(4000):
        al=np.isnan(dead);p=np.where(al,p+m*drift(p)*dt+np.sqrt(D*dt)*rng.normal(size=n),p);h=al&((p<.08*Vh)|(p>.92*Vh));dead[h]=(i+1)*dt;w[h]=p[h]>Vh/2
    print('  from now, strength %.1f: A wins %.0f%%, done within 30k %.0f%%, 100k %.0f%%, 200k %.0f%%'%(m,100*w.mean(),*(100*(dead<=q).mean() for q in(3e4,1e5,2e5))))
# what sits inside each hump
last=None
for l in open(H+'ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl'):
    if not l.endswith('\n'):break
    last=l
r=json.loads(last);s=r['slots'][0];print('web1 now sweeps',r['sweeps'],'V',s['V']);print('biggest point',s['O']);print('vertices',s['nv'])
