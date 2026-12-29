from parse_profile import *
def save(fn,data):
    with open(fn,'x',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=data[0]);wr.writeheader();wr.writerows(data)
def one(stem):
    s=stem.endswith(('shortBase','shortP'))
    ends=verify(stem+'_32');init=verify(stem+'_0')
    a0=amp(init[4]);n0=init[5]
    if s:
        h=decoded(stem,'M');p=decoded(stem,'P');assert len(p)==32
        baseP=surface(stem+'_0')
        assert sum(baseP)==len(init[3])
        c=list(map(int,p[-1][2:]))
        assert any(np.array_equal(c,np.roll(surface(stem+'_32'),i)) for i in range(10))
    else:
        h=rows(stem,'M')
    g=list(csv.reader(open(stem+'.geom')));assert len(h)==32 and len(g)==33
    data=[]
    for i,r in enumerate(h):
        N,n=map(int,r[8:10]);b=np.array(list(map(int,r[18:])))
        assert len(b)==10 and int(r[1])==i and sum(b)==N
        assert abs(float(r[6])-amp(b))<1e-12 and abs(float(r[5])-a0)<1e-12
        assert abs(float(g[i+1][2])-n*math.log(4)+.8*N+.02*(N-1024)**2)<1e-6
        if int(r[2]):
            assert (N,n)==(len(init[0]),n0) and g[i+1][2]==g[0][2] and g[i+1][7:]==g[0][7:]
            if s:
                z=np.array(list(map(int,p[i][2:])))
                assert sum(z)==sum(baseP) and np.all((z-baseP)%3==0)
                # A spatial wall at negative-apex bin k also borders k-1.
                shift=z-baseP
                assert np.array_equal(b-init[4],shift+np.roll(shift,-1))
            else:
                assert init[3]==ends[3] and np.all((b-init[4])%2==0)
        data.append([float(r[4]),float(r[6])-a0,float(r[7]),amp(list(map(int,p[i][2:])))-amp(baseP) if s else 0.,int(r[16])])
    assert any(np.array_equal(np.roll(b,i),ends[4]) for i in range(10))
    return np.array(data)
def report():
    rng=np.random.default_rng(49001)
    raw=[];result=[]
    for tag,left,right in [('edge short','shortOld','shortNew'),('edge long','longOld','longNew'),('vertex short','shortBase','shortP')]:
        X=np.array([[one(n+'_'+a) for n in names] for a in [left,right]])
        for i,n in enumerate(names):
            for j,arm in enumerate(['base','new']):
                x=X[j,i]
                raw.append(dict(tag=tag,run=n,method=arm,seconds=sum(x[:,0]),accepted=int(sum(x[:,4])),mean_dA=x[:,1].mean(),rms_dA=np.sqrt(np.mean(x[:,1]**2)),mean_dS=x[:,3].mean() if tag.startswith('vertex') else '',rms_dS=np.sqrt(np.mean(x[:,3]**2)) if tag.startswith('vertex') else ''))
        for k,key in [(1,'A'),(2,'profile'),(3,'spatial')]:
            if k==3 and not tag.startswith('vertex'):continue
            out=[]
            for j in range(2):
                a=X[j,:,:,k];tm=X[j,:,:,0]
                power=a**2 if k!=2 else a
                rate=power.sum(axis=1)/tm.sum(axis=1)
                pool=power.sum()/tm.sum()
                centered=32*np.var(a,axis=1,ddof=1).sum()/tm.sum() if k!=2 else np.nan
                ind=rng.integers(0,32,size=(5000,4,32))
                idx=np.arange(4)[None,:,None]
                boot=power[idx,ind].sum(axis=(1,2))/tm[idx,ind].sum(axis=(1,2))
                out.append((rate,pool,centered,boot))
            a,b=out;lo,hi=np.quantile(b[3]/a[3],[.025,.975])
            r=dict(tag=tag,metric=key,original=a[1],new=b[1],ratio=b[1]/a[1],lower=lo,upper=hi,centered=b[2]/a[2] if k!=2 else '',**dict(zip(names,b[0]/a[0])))
            print(tag,key,round(r['ratio'],3),round(lo,2),round(hi,2),r['centered'],flush=True);result.append(r)
    save('rates.csv',result);save('outcomes.csv',raw)
if __name__=='__main__':report()
