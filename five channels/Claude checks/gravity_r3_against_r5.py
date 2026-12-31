import json,os,numpy as np,subprocess,time
H=os.path.expanduser('~/mnt/');L=H+'large_volume_2026-12-08/runs/'
def cen(P,h):
    n,K=P.shape;out=np.empty_like(P);z=np.exp(2j*np.pi*np.arange(K)/K)
    for a,v in enumerate(P):
        c0=int(round(np.angle((v*z).sum())/(2*np.pi)*K));b=None
        for c in range(c0-4,c0+5):
            w=np.roll(v,K//2-c);d=abs(w[K//2-h:K//2].sum()-w[K//2+1:K//2+h+1].sum())
            if b is None or d<b[0]:b=(d,c)
        out[a]=np.roll(v,K//2-b[1])
    return out
def fit(m):
    K=len(m);i=np.arange(K);b=None
    for w in np.arange(2.5,K/3.2,.05):
        for c in np.arange(K/2-2,K/2+2.01,.1):
            x=(i-c)/w;s=abs(x)<np.pi/2;g=np.where(s,np.cos(np.clip(x,-1.5708,1.5708))**3,0);A=(g*m).sum()/(g*g).sum();e=((m-A*g-np.where(s,0,5))**2).mean()
            if b is None or e<b[0]:b=(e,w,c,A)
    return b
def meas(P):
    K=P.shape[1];h=14 if K==40 else 24;C=cen(P,h);m=C.mean(0);e,w,c,A=fit(m);N=8*A*w/3;s=w/N**.25
    # local stiffness on interior edges
    i=np.arange(K-1);ok=abs(i+.5-c)<.6*np.pi/2*w;d=np.diff(C,axis=1);t=(m[1:]+m[:-1])/2
    k1=np.mean((t/(2*d.var(0,ddof=1)))[ok]);return w,s,k1,.0765030989*s**(4/3)/k1,e**.5/A
def ex(p,ids,lo,hi,key,step,f='V'):
    R=[]
    for l in open(H+p):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if lo<r[key]<=hi and r[key]%step==0:R.append([x[f] for x in r['slots'] if x['id'] in ids])
    return np.array(R,float)/2
def big(run,n,step):
    # last n sweeps of a large profile file
    p=L+run+'/profile.jsonl';sz=os.path.getsize(p);bl=int(sz/300000*(1.0 if sz<2e8 else .5));f=open(p,'rb');f.seek(max(0,sz-int(n*560)));f.readline();R=[]
    for l in f:
        try:r=json.loads(l)
        except Exception:continue
        R.append((r['sw'],r['prof']))
    last=R[-1][0];return np.array([q for s,q in R if s>last-n and s%step==0],float)/2,last
def show(lab,P,step):
    n=50000//step;r=[]
    for a in range(0,len(P)-n+1,n):r.append(meas(P[a:a+n]))
    r=np.array(r);print('%-34s %d windows of 50k | w %.2f s0 %.3f | k1 %s mean %.4f | R %s mean %.2f | fit %.3f'%(lab,len(r),r[:,0].mean(),r[:,1].mean(),' '.join('%.4f'%x for x in r[:,2]),r[:,2].mean(),' '.join('%.2f'%x for x in r[:,3]),r[:,3].mean(),r[:,4].mean()),flush=True)
if __name__=='__main__':
    t=time.time()
    a=ex('ordinary5_Grown32k01/measurement/profiles.jsonl',(0,1),100000,200000,'sweeps',200)
    w=meas(a[:,0]);print('CHECK web 1, 100k window: mine w %.2f s0 %.4f k1 %.4f R %.3f | locked scorer (corrected) w 7.00 s0 .5326 k1 .0199 R 1.66'%w[:4],flush=True)
    show('r=5 grown 32k web 1',a[:,0],200);show('r=5 grown 32k web 2',a[:,1],200)
    b=np.concatenate([ex('exchange5_O50k01/exchange.jsonl',(1,3),250,1200,'epoch',50),ex('exchange5_O50k01R1/exchange.jsonl',(1,3),1200,12750,'epoch',50)])
    show('r=5 old 64k (C40 start)',b[:,0],200);show('r=5 old 64k (C15 start)',b[:,1],200)
    c=ex('ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl',(0,1),100000,200000,'sweeps',200);show('r=5 flat start 16k web 2',c[:,1],200);show('r=5 flat start 16k web 1',c[:,0],200)
    for run in('M64','R64'):
        P,last=big(run,100000,200);show('r=3 64k '+run,P,200)
