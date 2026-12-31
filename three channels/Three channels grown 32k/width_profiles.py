"""Checks using the archived 16k and 32k histories. Never edits the production directories."""
import os,sys,psutil,hashlib,json
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import numpy as np
from scipy.special import roots_legendre
base=Path('C:/cdt_phase_test')
home=base/'ordinary3_Grown32k01'
parent=base/'ordinary3_Fresh16k01'
def read(p):return json.loads(p.read_bytes())
def load(d,lo,hi,step):
    rows=[]
    if (d/'complete.json').exists():
        assert hashlib.sha256((d/'profiles.jsonl').read_bytes()).hexdigest()==read(d/'complete.json')['profiles']
    with open(d/'profiles.jsonl','rb') as stream:
        for m,line in enumerate(stream,1):
            t=m*4
            if t>hi:break
            if t<=lo or t%step:continue
            r=json.loads(line);assert r['sweeps']==t
            if t%1000==0:
                assert r['slots']==[x['state'] for x in read(d/('block_%08d'%t)/'verified.json')['items']]
            rows.append(r['slots'])
    assert len(rows)==(hi-lo)//step
    return rows
def fw(v):
    y=np.array(v,dtype=float)
    center=y.argmax()
    h=(y.min()+y.max())/2
    assert h<y.max()
    w=0.
    for sign in [-1,1]:
        z=y[(center+sign*np.arange(len(y)))%len(y)]
        k=np.flatnonzero(z<h)[0]
        w+=k-1+(z[k-1]-h)/(z[k-1]-z[k])
    return w
def actual(w,j):
    result={}
    for label in ['nv','V']:
        v=np.array([fw(r[j][label]) for r in w])
        assert len(v)==500
        result[label]=dict(mean=v.mean(),sd=v.std(ddof=1),q=np.percentile(v,[5,50,95]).tolist(),
            blocks=v.reshape(5,100).mean(1).tolist(),trace=v.tolist())
    return result
def pairs(V,seed):
    rng=np.random.default_rng(seed)
    result=[]
    for v in V:
        c=len(v);I=np.flatnonzero(np.roll(v,1)+np.roll(v,-1)>500)
        for i,j in (rng.choice(I,2,replace=False) for _ in range(24)):
            if min((i-j)%c,(j-i)%c)<3:continue
            if min(v[i],v[j])<=12:continue
            result.append(v[[(i-1)%c,i,(i+1)%c,(j-1)%c,j,(j+1)%c]])
    return np.array(result)
def fit(Q,res=128):
    # Full conditional support at fixed pair sum, independent of current split.
    l,a,r,u,b,v=Q.T[:,:,None];T=a+b
    x,w=roots_legendre(res)
    A=12+.5*(x+1)*(T-24);B=T-A
    def cost(y,z):return (y-z)**2/(y+z)
    def both(y,z):return cost(l,y)+cost(r,y)+cost(u,z)+cost(v,z)
    f=both(A,B)-both(a,b);g=np.cbrt(A)+np.cbrt(B)-np.cbrt(a)-np.cbrt(b)
    t=np.array([.04,.8])
    for it in range(24):
        logp=-t[0]*f-t[1]*g+np.log(w)
        P=np.exp(logp-logp.max(1,keepdims=True));P/=P.sum(1,keepdims=True)
        s=(P*f).sum(1);q=(P*g).sum(1)
        H=np.array([[(P*f*f).sum()-s@s,(P*f*g).sum()-s@q],[(P*f*g).sum()-s@q,(P*g*g).sum()-q@q]])
        delta=np.linalg.solve(H,[s.sum(),q.sum()]);t+=delta
        if abs(delta).max()<1e-8:break
    assert abs(delta).max()<1e-7
    return dict(Gamma=1/t[0],m=t[1],count=len(f))
def old():
    out={}
    for name in ('M64','R64','H1','H2','H3','H4'):
        w=list(map(json.loads,open(base/'large_volume_2026-12-08'/'runs'/name/'op2_log.jsonl')))
        y=[r for r in w if r['sweep']>w[-1]['sweep']-140000]
        h=np.mean([fw(r['nv']) for r in y])
        out[name]=dict(n=len(y),mean=h,scaled=h*(32000/np.mean([r['N41'] for r in y]))**.25)
    return out
if __name__=='__main__':
    w=load(home/'settle',120000,240000,200)
    v=load(parent/'measurement',100000,200000,200)
    out=dict(prior=old(),settle=[actual(w[-500:],j) for j in range(2)],parent=[actual(v,j) for j in range(2)])
    datasets=[pairs(np.array([r[j]['V'] for r in w[1::2]],float),821+j) for j in range(2)]
    out['fits']=[fit(q) for q in datasets]+[fit(np.concatenate(datasets),a) for a in (128,192)]
    print(out['fits'],flush=True)
    with open('actual_width_check.json','x') as f:json.dump(out,f,indent=1)
