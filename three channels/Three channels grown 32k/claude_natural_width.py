exec(open('/tmp/mcbase.py').read())
P=json.load(open('/tmp/act3.json'))
def sample(n,V,th,R,steps,flat,seed):
    k,m,p=th;rng=np.random.default_rng(seed);u=np.arange(n)-n/2+.5;B=.55*V**.25;s=np.where(abs(u)<B*np.pi/2,np.cos(np.clip(u/B,-1.5708,1.5708))**3,0) if not flat else np.ones(n)
    N=np.tile(s/s.sum()*(V-30*n)+30,(R,1));r=np.arange(R);out=[]
    for t in range(steps):
        i=rng.integers(0,n,R);j=(i+rng.integers(1,n,R))%n;adjm=((i-j)%n==1)|((j-i)%n==1);d=rng.normal(size=R)*rng.choice([20.,80.,300.,700.],R);d=np.where(adjm,0,d)
        a,b=N[r,i],N[r,j];A=a+d;Bq=b-d;ok=(A>F0)&(Bq>F0);A1=np.where(ok,A,a);B1=np.where(ok,Bq,b)
        def loc(x,q):
            l=N[r,(q-1)%n];h=N[r,(q+1)%n];return k*((x-l)**2/(x+l)+(x-h)**2/(x+h))+m*np.cbrt(x)+p*np.log(x)
        dE=loc(A1,i)-loc(a,i)+loc(B1,j)-loc(b,j);g=ok&(np.log(rng.random(R))<-dE);N[r,i]=np.where(g,A,a);N[r,j]=np.where(g,Bq,b)
        if t>=steps*.5 and t%4000==0:out+=[(fw(v),v.sum()**2/(v*v).sum()) for v in N]
    return np.array(out)
def real(j,lo=120000):
    o=[]
    for l in open(os.path.expanduser('~/mnt/ordinary3_Grown32k01/settle/profiles.jsonl')):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']>lo and r['sweeps']%400==0:v=np.array(r['slots'][j]['V'],float);o.append((fw(v),v.sum()**2/(v*v).sum()))
    return np.array(o)
import os
q=lambda a:' '.join('%.1f'%x for x in np.percentile(a,[.5,5,50,95,99.5]))

import sys
fl=int(sys.argv[1]);a=[]
th=P['both|no size term']
import types
def longrun(n,V,th,R,steps,flat,seed):
    k,m,p=th;rng=np.random.default_rng(seed);u=np.arange(n)-n/2+.5;B=.55*V**.25;s=np.where(abs(u)<B*np.pi/2,np.cos(np.clip(u/B,-1.5708,1.5708))**3,0) if not flat else np.ones(n)
    N=np.tile(s/s.sum()*(V-30*n)+30,(R,1));r=np.arange(R);S=[]
    for t in range(steps+1):
        i=rng.integers(0,n,R);j=(i+rng.integers(1,n,R))%n;adjm=((i-j)%n==1)|((j-i)%n==1);d=rng.normal(size=R)*rng.choice([40.,150.,400.,900.],R);d=np.where(adjm,0,d)
        a,b=N[r,i],N[r,j];A=a+d;Bq=b-d;ok=(A>F0)&(Bq>F0);A1=np.where(ok,A,a);B1=np.where(ok,Bq,b)
        def loc(x,q):
            l=N[r,(q-1)%n];h=N[r,(q+1)%n];return k*((x-l)**2/(x+l)+(x-h)**2/(x+h))+m*np.cbrt(x)+p*np.log(x)
        dE=loc(A1,i)-loc(a,i)+loc(B1,j)-loc(b,j);g=ok&(np.log(rng.random(R))<-dE);N[r,i]=np.where(g,A,a);N[r,j]=np.where(g,Bq,b)
        if t%(steps//8)==0:
            w=np.array([fw(v) for v in N]);e=N.sum(1)**2/(N*N).sum(1);print('start %s step %6d: width %.1f sd %.1f [5,95%%: %s] | eff %.1f sd %.1f [0.5,5,95%%: %s]'%('flat' if flat else 'hump',t,w.mean(),w.std(),' '.join('%.1f'%x for x in np.percentile(w,[5,95])),e.mean(),e.std(),' '.join('%.1f'%x for x in np.percentile(e,[.5,5,95]))),flush=True)
longrun(40,32000,th,400,int(sys.argv[2]),fl,5+fl)
