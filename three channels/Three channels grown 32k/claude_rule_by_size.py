import json,os,numpy as np
H=os.path.expanduser('~/mnt/')
def load(p,ids,step,lo,key='sweeps'):
    R=[]
    for l in open(H+p):
        if not l.endswith('\n'):break
        r=json.loads(l);t=r[key]
        if t%step==0 and t>lo:R.append([s['V'] for s in r['slots'] if s['id'] in ids])
    return np.array(R,float)
S={}
def last(run,n,step):
    p=H+'large_volume_2026-12-08/runs/'+run+'/profile.jsonl';sz=os.path.getsize(p);f=open(p,'rb');f.seek(max(0,sz-int(n*560)));f.readline();R=[]
    for l in f:
        try:r=json.loads(l)
        except Exception:continue
        R.append((r['sw'],r['prof']))
    e=R[-1][0];return np.array([q for s,q in R if s>e-n and s%step==0],float)
a=load('ordinary3_Fresh16k01/measurement/profiles.jsonl',(0,1),400,40000);S['16k flat web 1']=a[:,0];S['16k flat web 2']=a[:,1]
a=load('ordinary3_Grown32k01/settle/profiles.jsonl',(0,1),400,80000);S['32k grown web 1']=a[:,0];S['32k grown web 2']=a[:,1]
for r in('M64','R64'):S['64k '+r]=last(r,140000,400)
for r in('H1','H2','H3','H4'):S['260k '+r]=last(r,140000,400)
rng=np.random.default_rng(0)
def feats(V,cut):
    n=V.shape[1];X=[];L=[]
    for t,v in enumerate(V):
        nb=(np.roll(v,1)+np.roll(v,-1))/2;ok=np.where(nb>cut)[0]
        for _ in range(16):
            i,j=rng.choice(ok,2,replace=False)
            if min((i-j)%n,(j-i)%n)<3:continue
            sg=np.sqrt(30*min(nb[i],nb[j])*.5)*1.0
            g=np.linspace(-6,6,121)*sg;lo=-(v[i]-12);hi=v[j]-12
            g=g-0;q=(g>lo)&(g<hi)
            Ni=np.where(q,v[i]+g,50);Nj=np.where(q,v[j]-g,50);f=np.zeros((3,121))
            for N,c in((Ni,i),(Nj,j)):
                for m in(v[(c-1)%n],v[(c+1)%n]):f[0]+=(N-m)**2/(N+m)
                f[1]+=N**(1/3);f[2]+=np.log(N)
            f=np.where(q,f,np.nan);X.append(f-f[:,60:61]);L.append(t)
    return np.array(X),np.array(L)
def fit(X,use):
    q=np.isfinite(X[:,0]);Y=np.nan_to_num(X);th=np.array([1/30.]+[0.]*2);sc=np.array([1,1,1.])
    for it in range(60):
        e=-np.einsum('k,nkg->ng',th[:3],Y);e=np.where(q,e,-np.inf);e-=e.max(1,keepdims=True);p=np.exp(e);p/=p.sum(1,keepdims=True)
        m=np.einsum('ng,nkg->nk',p,Y);g=m.sum(0);C=np.einsum('ng,nkg,nlg->kl',p,Y,Y,optimize=True)-np.einsum('nk,nl->kl',m,m)
        idx=list(use);d=np.zeros(3);d[idx]=np.linalg.solve(C[np.ix_(idx,idx)],g[idx]);d*=min(1,1/(1e-9+abs(d/np.array([.02,3,8])).max()));th=th+d
        if abs(d).max()<1e-7:break
    return th
P={}
for k,V in S.items():
    cut=250 if ('16k' in k or '32k' in k) else 300;X,L=feats(V,cut)
    print(k,len(V),'snapshots',end=' ',flush=True)
    for nm,use in(('no size term',(0,1)),):
        t=fit(X,use);bl=(L*10//len(V));B=np.array([fit(X[bl!=q],use) for q in range(10)]);se=np.sqrt(9/10*((B-B.mean(0))**2).sum(0))
        print('   %-13s Gamma %.1f+-%.1f  mu/Gamma %.2f+-%.2f  lnN power %.2f+-%.2f'%(nm,1/t[0],se[0]/t[0]**2,t[1],se[1],t[2],se[2]));P[k,nm]=t
json.dump({k[0]+'|'+k[1]:list(v) for k,v in P.items()},open('/tmp/act4.json','w'))
