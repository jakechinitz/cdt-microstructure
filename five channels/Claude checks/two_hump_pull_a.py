import json,os,numpy as np
H=os.path.expanduser('~/mnt/');T=[];A=[];o=0
for p in('ordinary5_Fresh16k01/discard','ordinary5_Fresh16kFrozen01/measurement'):
    for l in open(H+p+'/profiles.jsonl'):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']%40==0:T.append(o+r['sweeps']);A.append([x['V'] for x in r['slots']])
    o=80000
T=np.array(T);A=np.array(A,float);print('measured sweeps',T[-1]-80000)
v=A[:,0]
# moving cut: gaps are the lowest 3-layer averages near layers 5-11 and 24-32
x=[]
for q in v:
    s=(np.roll(q,1)+q+np.roll(q,-1))/3
    g1=4+int(np.argmin(s[4:13]));g2=22+int(np.argmin(s[22:36]))
    a=q[g1:g2].sum();x.append(a/q.sum())
x=np.array(x)*16000
for b in range(-40000,T[-1]-80000,10000):
    m=(T-80000>b)&(T-80000<=b+10000);print('%7d A share %.0f%%'%(b,100*x[m].mean()/16000),end=';')
print()
use=T>40000;y=x[use]-8000;n=len(y)
print('lagged variance of A change:');L=[]
for s in(1000,2000,4000,8000,16000,32000):
    k=s//40;d=y[k:]-y[:-k];L.append((s,d.var()));print('  %6d sweeps sd %.0f'%(s,d.std()))
S=np.array(L);D=np.polyfit(S[1:5,0],S[1:5,1],1);print('D per sweep %.0f, fast jitter sd %.0f'%(D[0],np.sqrt(max(D[1],0)/2)))
# smoothed drift regression
B=50;z=y[:n//B*B].reshape(-1,B).mean(1)
for k in(2,5,10):
    X=z[:-k];Y=z[k:]-z[:-k];s=(X*Y).sum()/(X*X).sum();res=Y-s*X;se=np.sqrt(res.var()/(X*X).sum()*k)
    print('  measured pull over %d sweeps: rate %.2e +- %.1e per sweep'%(k*B*40,s/(k*B*40),se/(k*B*40)))
# Gamma from neighbour differences, inside the hump
def gamma(V,lo=300):
    G=[]
    for w in np.array_split(V,max(1,len(V)//125)):
        m=w.mean(0);d=w-np.roll(w,-1,1)-(m-np.roll(m,-1));t=m+np.roll(m,-1)
        ok=(m>lo)&(np.roll(m,-1)>lo);G+=list((2*d.var(0)/t)[ok])
    return np.median(G),np.mean(G)
g2=gamma(A[T>90000,1]);g1=gamma(A[T>90000,0]);print('Gamma web2 median %.1f mean %.1f | web1 %.1f %.1f'%(*g2,*g1))
def fw(v):
    v=np.array(v,float);v-=v.min();q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        m=0
        while m<len(v)-1 and v[(q+s*(m+1))%len(v)]>=h:m+=1
        a,b=v[(q+s*m)%len(v)],v[(q+s*(m+1))%len(v)];t+=m+(a-h)/(a-b)
    return t
u=A[T>100000,1];al=np.mean([np.roll(q,20-int(np.round(np.angle((q*np.exp(2j*np.pi*np.arange(40)/40)).sum())/(2*np.pi)*40))) for q in u],0);W=fw(al)
Vh=16000-40*50;b=W/1.309/Vh**.25
for G in(g2[0],g2[1]):
    c=9/(G*b*b);F=c*(2*np.sqrt(Vh/2)-np.sqrt(Vh));a=D[0]/2*c/(2*(Vh/2)**1.5);sc=np.sqrt(D[0]/(2*a))
    print('Gamma %.1f width %.1f c %.2f cost of equal split %.0f, predicted pull rate %.1e/sweep (e-fold %.0f sweeps), flip scale %.0f'%(G,W,c,F,a,1/a,sc))
    from math import erf
    f=.5*(1+erf(-abs(y[-125:].mean())/sc/2**.5));print('   now A %.0f%%, chance of flip %.1f%%'%(100*x[-125:].mean()/16000,100*f))
    rng=np.random.default_rng(1);N=4000;dt=200
    def sim(x0,steps):
        p=np.full(N,float(x0));dead=np.full(N,np.nan);fl=np.zeros(N,int);sg=np.sign(p)
        for i in range(steps):
            al_=np.isnan(dead);V1=np.clip(Vh/2+p,300,Vh-300);dr=-D[0]/2*c/2*(1/np.sqrt(V1)-1/np.sqrt(Vh-V1))
            p=np.where(al_,p+dr*dt+np.sqrt(D[0]*dt)*rng.normal(size=N),p)
            nw=np.where(p>2000,1,np.where(p<-2000,-1,sg)) if False else np.sign(p)
            dead[al_&(abs(p)>Vh/2-700)]=(i+1)*dt
        return dead
    d=sim(0,5000);print('   from equal: median time to one hump %.0fk, 10-90%% %.0fk-%.0fk'%(np.nanmedian(d)/1e3,*(np.nanpercentile(d,[10,90])/1e3)))
    d=sim(y[-125:].mean(),5000);print('   from now: median %.0fk more, 10-90%% %.0fk-%.0fk'%(np.nanmedian(d)/1e3,*(np.nanpercentile(d,[10,90])/1e3)))
