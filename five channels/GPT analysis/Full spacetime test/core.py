from run import *
def kernel(S,B,dt):
    c=coeff(dt)
    a=B;b=S@a
    y=c[0]*a+c[1]*b
    for w in c[2:]:
        a,b=b,2*(S@b)-a
        y+=w*b
    return y
def test():
    # Time labels are checked on all original controls after fixing vertex ordering.
    for j,(name,v,x) in enumerate(references()):
        if name!='joined4':
            tt=v[np.sort(x,axis=1)]
            assert np.all(tt==np.sort(tt,axis=1))
    v,x=flat(3)
    _,base,k,hi,faces,ij,nb,G=graph(v,x)
    # Independent trace check by dense eigen-decomposition on 1944 simplices.
    S=G*.2;n=len(x)
    w,R=np.linalg.eigh(S.toarray())
    rng=np.random.default_rng(814)
    B=(2*rng.integers(0,2,(n,16),dtype=np.int8)-1).astype(float)
    abc=heat(S,1.,B[:,:3]/np.sqrt(n),np.random.default_rng(814))
    result={}
    for t in [4,16,64,256,512]:
        den=(np.exp((w-1)*t)@((R.T@B)**2)).mean()
        second=(kernel(S,B,t/2)**2).sum()/16
        assert abs(den-second)<1.e-7 and abs(abc['tr%d'%t]-den)<1.e-7
        result[t]=dict(dense=den,half=second,cheb=abc['tr%d'%t],exact_trace=np.exp((w-1)*t).sum())
    with (out/'validation.json').open('x') as f:json.dump(result,f,indent=2)
    print('dense checks passed',flush=True)

def checkone(i,row):
    v,x=read(row.path);n=len(x)
    _,base,k,hi,faces,ij,nb,G=graph(v,x)
    S=G*.2
    counts=np.bincount(base)
    sel=np.argsort(-counts,kind='stable')
    nsl=np.searchsorted(np.cumsum(counts[sel]),n/2)+1
    core=np.isin(base,sel[:nsl])
    U=2.*np.random.default_rng(47600+i).integers(0,2,(n,16),dtype=np.int8)-1
    res=[]
    means={}
    # E_Z [(H(t/2) Z)_i^2] = H(t)_ii for iid signs. 
    last=0
    for t in [16,32,64,128,256,512]:
        U=kernel(S,U,(t-last)/2);last=t
        for lab,mask in [('all',np.ones(n,bool)),('core',core),('outer',~core)]:
            p=np.einsum('ij,ij->j',U[mask],U[mask])/mask.sum()
            rec=dict(branch=row.branch,step=int(row.step),probe=lab,core_layers=nsl,core_share=core.mean(),
                     t_end=t,n=n,trace=p.mean()*mask.sum(),prob=p.mean())
            if lab in means:
                prev=means[lab]
                rec.update(ds=-2*np.log2(p.mean()/prev.mean()),se=2/np.log(2)*np.std(p/p.mean()-prev/prev.mean(),ddof=1)/4)
            means[lab]=p
            res.append(rec)
    return res
if __name__=='__main__':
    test()
    rows=[]
    for i,r in saved().iterrows():
        if i%3==2:
            rows+=checkone(i,r);print(i,r.branch,flush=True)
    pd.DataFrame(rows).to_csv(out/'core.csv',index=False,mode='x')
