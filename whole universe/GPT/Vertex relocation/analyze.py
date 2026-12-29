from study import *
def stat(x):
    d=x[...,1];t=x[...,0].sum(axis=(-2,-1))
    return np.stack([(d*d).sum(axis=(-2,-1))/t,x[...,2].sum(axis=(-2,-1))/t, d.var(axis=-1).sum(axis=-1)*d.shape[-1]/t],axis=-1)
def measure(n,m):
    s=n+'_mixed'+str(m);a=rows(s,'M')
    assert len(a)==12
    k=verify(s+'_0');e=verify(s+'_12')
    b=list(csv.reader(open(s+'.geom')))
    assert len(b)==13
    for r,t in zip(a,b[1:]):
        assert int(t[7])==0 and int(r[8])==int(t[1])
        n0,M=int(r[9]),int(r[8])
        assert abs(math.log(4)*n0-.8*M-.02*(M-1024)**2-float(t[2]))<1.e-6
        assert sum(ints(r[18:]))==M and abs(amp(ints(r[18:]))-float(r[6]))<1.e-10
        assert abs(float(r[5])-amp(k[4]))<1.e-10
    assert any(np.array_equal(np.roll(e[4],i),ints(a[-1][18:])) for i in range(10))
    return np.array([[float(r[4]),float(r[6])-float(r[5]),float(r[7]),*map(float,r[10:18])] for r in a])
def summarize():
    d=np.array([[measure(n,i) for n in names] for i in range(2)])
    t=[];rng=np.random.default_rng(20301)
    for i,n in enumerate(names+['pooled']):
        x,y=d[:,i:i+1] if i<4 else d
        rate=stat(y)/stat(x)
        def boots(a):
            return stat(a[np.arange(len(a))[None,:,None],rng.integers(12,size=(5000,len(a),12))])
        lo,hi=np.percentile(boots(y)/boots(x),[2.5,97.5],axis=0)
        print(n,'rates',rate.round(3),'lo',lo.round(3),'hi',hi.round(3),'times',round(x[...,0].sum(),2),round(y[...,0].sum(),2),'counts',y[...,3:].sum(axis=(0,1)))
        for j,z in enumerate(['A','hist','centered']):
            t.append([n,z,stat(x)[j],stat(y)[j],rate[j],lo[j],hi[j],x[...,0].sum(),y[...,0].sum(),int(y[...,-1].sum())])
    with open('benchmark.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['input','metric','mixedRate','augmentedRate','ratio','lower','upper','mixedSeconds','augmentedSeconds','accepted']);w.writerows(t)
    print('rms',np.sqrt(np.mean(d[...,1]**2,axis=(1,2))))
def pilots():
    k=[q for n in names for q in json.loads(Path(n+'.json').read_text())[0]]
    for m in ['tree','fit']:
        a=[r for r in k if r[2]==m];print(m,sum(r[4] for r in a)/(512*len(a)),sum((Counter(r[5]) for r in a),Counter()))
    p=[q for n in names for q in csv.DictReader(open(n+'_pilot.csv'))]
    print(Counter(q['step'] for q in p),len(set((q['start'],q['case']) for q in p if q['step']=='ok')))
    for n in names:
        q=rows(n+'_qa1','M')[0];print(n,q[4],q[10:18])
if __name__=='__main__':
    pilots()
    if 'pilot' not in sys.argv:summarize()
