"""Exploratory diagnostics only. Run in this folder with python -B diagnose.py."""
from pathlib import Path
import os,sys,json,math,hashlib,functools
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
sys.dont_write_bytecode=True
import numpy as np
from scipy.signal import lfilter
from scipy.fft import dct
here=Path(__file__).resolve().parent
out=here.parent
root=Path("C:/cdt_phase_test")
sys.path[:0]=[str(out.parent),str(root/"match")]
import match_analysis as M
import score_grown32 as orig
C=orig.C
def read(p):return json.loads(p.read_bytes())
def save(name,v):
    with (here/name).open("x") as h:json.dump(orig.clean(v),h,indent=1,allow_nan=False)
def summary(q):return np.quantile(q,[.025,.5,.975]).tolist()
@functools.lru_cache(None)
def grid(K):
    w=np.repeat(np.linspace(.8,K/3,500),21)
    c=np.tile(np.linspace(K/2-1,K/2+1,21),500)
    b=(np.arange(K)[None,:]-c[:,None])/w[:,None]
    inside=np.abs(b)<np.pi/2
    v=np.where(inside,np.maximum(0,np.cos(b))**3,0.)
    return w,c,v/np.linalg.norm(v,axis=1)[:,None],(~inside).astype(float)
def fit(m):
    # Same grid as fit_profile, with A eliminated algebraically. Check against original.
    w,c,F,B=grid(len(m))
    j=np.argmin(B@(25-10*m)-(F@m)**2)
    cen=c[j]
    i=np.arange(len(m))
    def evalA(t):return M._fit_A(m,i,cen,t)
    lo,hi=w[j]*.97,w[j]*1.03
    g=(math.sqrt(5)-1)/2
    for _ in range(60):
        a,b=hi-g*(hi-lo),lo+g*(hi-lo)
        if evalA(a)[1]<evalA(b)[1]:hi=b
        else:lo=a
    t=(lo+hi)/2
    return t,cen,evalA(t)[0]
def pairs(K,w,c,edge=.6):
    ok=abs(np.arange(K)-c)<w*edge*math.pi/2
    return np.where(ok[:-1]&ok[1:])[0]
def residual(P,m,j):
    return (P[:,j+1]-P[:,j]*(m[j+1]/m[j]))/np.sqrt(m[j])
def stiff(y,a):
    return np.average(.5/y.var(axis=0,ddof=1),weights=a)
def raw(P,hw=None,edge=.6,returnP=False):
    if hw is None:
        rough=fit(M.centre(P,12)[0].mean(0))[0]
        hw=min((P.shape[1]-1)//2-1,max(3,round(math.pi/2*rough)))
    X=M.centre(P,hw)[0]
    m=X.mean(0)
    w,c,A=fit(m)
    j=pairs(len(m),w,c,edge)
    y=residual(X,m,j)
    k=stiff(y,m[j])
    s=w/(8*A*w/3)**.25
    d=dict(w=w,i0=c,A=A,k1=k,s0t=s,R=C*s**(4/3)/k,half=hw,npairs=len(j))
    return (d,X,m,j,y) if returnP else d
def correction(d,K=40,samples=20000):
    # Same surrogate and seeds as in the lock, using local pairs only.
    r=[]
    for roll in (True,False):
        X=M.synthetic(K,d['A'],d['w'],d['k1'],.001,samples,np.random.default_rng(12345),roll=roll)
        if roll:X=M.centre(X,d['half'])[0]
        m=X.mean(0)
        w,c,A=fit(m)
        j=pairs(K,w,c)
        r.append(C*(w/(8*A*w/3)**.25)**(4/3)/stiff(residual(X,m,j),m[j]))
    return r[1]/r[0]
def bands(y):
    u=dct(y,axis=1,norm="ortho")
    return np.array([np.var(t,axis=0,ddof=1).mean() for t in np.array_split(u,3,axis=1)])
def splitvar(y,n):
    within=y-y.reshape(n,-1,y.shape[1]).mean(axis=1).repeat(len(y)//n,axis=0)
    return within,1-np.sum(within**2)/np.sum((y-y.mean(axis=0))**2)
def info(y,a):
    # instantaneous influence on log ratio through local variance, fixed mean/weights
    p=a/y.var(0,ddof=1)
    return (y**2/y.var(0,ddof=1))@(p/p.sum())
def corr(y,t):
    y=y-y.mean(axis=0)
    return (y[:-t]*y[t:]).mean()/(y**2).mean()
def diag(P):
    d,X,m,j,y=raw(P,returnP=True)
    a=m[j]
    bias=correction(d,P.shape[1])
    R=d['R']*bias
    stats=dict(fit=d,corrected=R,correction_factor=bias,bands=bands(y),per_edge=.5/y.var(0,ddof=1))
    stats['lag']={str(t*200):corr(y,t) for t in (1,5,10,25,50,100)}
    influence=info(y,a)
    stats['effective_variance_looks']=len(y)/(2*M.tau_int(influence))
    stats['effective_edge_looks']=np.array([len(y)/(2*M.tau_int(z)) for z in y.T])
    stats['lag_R']={str(t*200):corr(influence,t) for t in (1,5,10,25,50,100)}
    stats['V_corr']=np.corrcoef(P.sum(1),influence)[0,1]
    z=P.sum(1)-P.sum(1).mean()
    stats['partial_volume_R']=R*d['k1']/stiff(y-np.outer(z,z@y/(z@z)),a)
    stats['reverse']=raw(P[:,::-1])
    stats['edge_raw']={str(e):raw(P,edge=e)['R'] for e in (.3,.4,.5,.6,.7,.8)}
    stats['blocks']={}
    for n in [2,4,10,20]:
        within,share=splitvar(y,n)
        # within-block estimator, df adjustment for n means
        vals=np.array([raw(np.concatenate((P[:s.start],P[s.stop:])))['R'] for s in
            (slice(h*len(P)//n,(h+1)*len(P)//n) for h in range(n))])
        stats['blocks'][str(100000//n)]=dict(between_share=share,
            within_fixed_ratio=R*d['k1']/stiff(within,a)*(len(y)-1)/(len(y)-n),
            jk_log_se=np.log(vals).std()*np.sqrt(n-1),deleted_R=vals*bias)
    stats['halves']=[raw(q) for q in np.split(P,2)]
    stats['quarters']=[raw(q) for q in np.split(P,4)]
    return stats
def get_data():
    p=root/'ordinary5_Grown32k01/measurement/profiles.jsonl'
    assert orig.sha(p)==read(out/'secondary.json')['inputs'][p.as_posix()] if p.as_posix() in read(out/'secondary.json')['inputs'] else orig.sha(p)==read(out/'secondary.json')['inputs'][str(p)]
    X=[]
    with p.open() as f:
        for i,line in enumerate(f,1):
            if i<=25000:continue
            r=json.loads(line)
            assert r['sweeps']==4*i
            X.append([x['V'] for x in r['slots']])
    return np.asarray(X).transpose(1,0,2)/2
def audit():
    orig.check_manifest(orig.LOCK)
    orig.check_manifest(orig.CODE)
    D={}
    for name,full in zip(orig.NAMES,get_data()):
        ref=read(out/name/'match.json')['result']
        _,P,_,_=M.load(str(out/name/'profile.jsonl'),0,1)
        assert np.array_equal(full[49::50],P)
        z=diag(P)
        a=z['fit']
        for k in ['w','i0','A','k1','s0t']:
            assert abs(a[k]-ref[k])<1e-8
        assert abs(z['corrected']-orig.ratio(ref['corrected']))<1e-8
        z['every4']=raw(full)
        z['all_offsets_raw']=summary([raw(full[t::50])['R'] for t in range(50)])
        z['full_vs_quarter']=z['fit']['R']/np.mean([q['R'] for q in z['quarters']])
        z['independent_conversion']=ref['corrected']['G3_over_a2']/(math.sqrt(3)/(16*math.log(2)))
        D[name]=z
        print(name,a,z['corrected'],z['independent_conversion'],z['all_offsets_raw'],z['every4'],flush=True)
    save('observed.json',D)
if __name__=='__main__':audit()
