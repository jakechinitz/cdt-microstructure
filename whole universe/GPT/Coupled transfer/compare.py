from validate import *
def load(stem):
    m=decoded(stem,'M');assert len(m)==32
    return np.array([[float(r[4]),float(r[6])-float(r[5]),float(r[7])] for r in m])
def stats(a):
    sec=a[...,0].sum(axis=(-2,-1))
    d=a[...,1]
    return np.stack([np.square(d).sum(axis=(-2,-1))/sec, d.var(axis=-1).sum(axis=-1)*32/sec,a[...,2].sum(axis=(-2,-1))/sec],axis=-1)
def sup(stem):
    data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
    v=[set() for _ in range(10)]
    for j,t in zip(phase(data),data):v[j].update(t[:5])
    return v
def dist(x,y):
    return min(sum(len(u^v) for u,v in zip(x,y[i:]+y[:i])) for i in range(10))
def summary(tag,ref):
    rng=np.random.default_rng(1729)
    for n in names:
        a=n+'_'+tag;b='../Volume transfer/'+n+'_'+ref
        x=sup(a+'_0');assert x==sup(b+'_0')
        assert dist(x,sup(a+'_32'))==0
        changes=dist(x,sup(b+'_32'))
        accepted=sum(int(r[16]) for r in rows(a,'M'))
        for s in (a,b):
            r=load(s);results.append([tag,n,'coupled' if a==s else 'grouped',r[:,0].sum(),np.sqrt((r[:,1]**2).mean()),*stats(r[None]),accepted if a==s else '',0 if a==s else changes])
    def arrays(path,z):return np.stack([load(path+n+'_'+z) for n in names])
    a=arrays('',tag);b=arrays('../Volume transfer/',ref)
    def boot(v):return stats(v[np.arange(4)[None,:,None],rng.integers(32,size=(5000,4,32))])
    for i,n in enumerate(names+['Pooled']):
        x,y=(a[i:i+1],b[i:i+1]) if i<4 else (a,b)
        r=stats(x)/stats(y)
        print(tag,n,r.round(3))
        ratios.append([tag,n,*r])
    interval=np.percentile(boot(a)/boot(b),[2.5,97.5],axis=0)
    print('95%',interval)
    for q,r in zip(['low','high'],interval):ratios.append([tag,q,*r])
    print('RMS',*(np.sqrt(np.mean(v[...,1]**2)) for v in [a,b]))
    print('support',[(q[1],q[-1]) for q in results if q[0]==tag and q[2]=='grouped'])
if __name__=='__main__':
    results=[];ratios=[]
    summary('brief','shortBase')
    if 'short' not in sys.argv:
        summary('extended','longOld')
        for f,h,data in [('scores','test,start,arm,seconds,rms,rate,centeredRate,histogramRate,accepted,supportDiffLast',results),('ratios','test,start,rate,centeredRate,histogramRate',ratios)]:
            with open(f+'.csv','x',newline='') as out:
                out.write(h+'\n');csv.writer(out).writerows(data)
