from pathlib import Path
import numpy as np, json,csv
def get(tag):
    return list(map(json.loads,Path(tag+'.jsonl').read_text().splitlines()))
par={r['name']:r['sign'] for r in get('reference')}
T=2*np.unique(np.round(np.geomspace(4,1200,22)).astype(int))
def d(p):
    return -2*np.diff(np.log(p),axis=-1)/np.diff(np.log(T))
def spec(rows):
    a,b=[np.array([r[k] for r in rows]) for k in ('allP','P')]
    def pk(x):
        return d(x.mean(-1)).mean(0).max()
    ds=d(b.mean(-1))
    j=ds.mean(0).argmax()
    leave=[pk(np.delete(b,i,axis=0)) for i in range(len(rows))]
    return dict(all=pk(a),hump=pk(b),change=pk(b)-pk(a),meanpk=ds.max(1).mean(),
      start=T[j],end=T[j+1],min_loo=min(leave),max_loo=max(leave),
      probes1=pk(b[:,:,:2]),probes2=pk(b[:,:,2:]),frac=np.mean([r['starts']/r['n'] for r in rows]))
probs=np.array([1,5,10,25,50,75,90,95])
keys=['q'+str(p) for p in probs]+['span','mean']
def dist(h,n):
    c=h.cumsum()
    assert h[0]==0 and c[-1]%(n-1)==0
    s=c[-1]//(n-1)
    assert h[1]==4*s
    tar=c[-1]*probs/100
    j=np.searchsorted(c,tar)
    q=j-.5+(tar-c[j-1])/h[j]
    return np.r_[q,q[6]-q[2],h@np.arange(len(h))/(n*s)]
def spatial(r,part=2):
    n=np.asarray(r['mass'])
    ok=20*n>7*n.max()
    inside=ok&np.roll(ok,1)&np.roll(ok,-1)
    assert set(map(int,r['spatial']))==set(np.flatnonzero(ok))
    x=np.full((len(n),len(keys)),np.nan)
    for idx,hh in r['spatial'].items():
        h=np.array(hh)
        i=int(idx)
        x[i]=dist(h[part] if part<2 else h.sum(0),n[i])
    flip=(par[r['name']]*(-1.)**np.arange(len(n)))[:,None]
    def avg(z):
        return 100*((z-.5*(np.roll(z,1,0)+np.roll(z,-1,0)))*flip)[inside].mean(0)
    scores=avg(np.log(x/np.cbrt(n[:,None])))
    assert np.isfinite(scores).all()
    diff=avg(np.log(x[:,[6]]/x[:,[2]]))[0]
    assert np.isclose(diff,scores[6]-scores[2])
    return dict(zip(keys,scores))|dict(change=diff,layers=int(inside.sum()),near=x[inside,2].mean(),far=x[inside,6].mean(),raw10=avg(np.log(x))[2],raw90=avg(np.log(x))[6])
def decide(v,calm):
    mag=abs(v['q10'])
    far=v['q90']*np.sign(v['q10'])
    if mag<3 or far<-3: return 'unresolved'
    trend='shrinking' if far<=mag-3 else 'growing' if far>=mag+3 else 'steady'
    back=abs(far)<=mag/2 and abs(far)<=calm+3
    excess=abs(far)>=10 and abs(far)>calm+3
    return trend+' / '+('faded' if back else 'persistent excess' if excess else 'intermediate')
def output(f,x):
    with open(f,'x',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(x[0]));w.writeheader();w.writerows(x)
def analyze(save=False):
    frames=[];table=[];dims=[];seen=set()
    for tag in ['primary','repeat']:
        if not Path(tag+'.jsonl').exists():continue
        samples=get(tag)
        if len(samples)!=16:
            print(tag,'incomplete',len(samples))
            continue
        for name in par:
            rr=[r for r in samples if r['name']==name]
            assert [r['t'] for r in rr]==[400000+60000*j+10000*(tag=='repeat') for j in range(4)]
            for r in rr:
                assert r['hash'] not in seen and sum(r['mass'])*2==r['N41'] and sum(r['slabs'])==r['n']
                seen.add(r['hash'])
                assert r['ties']==0
                for part in [2,0,1]:
                    frames.append(dict(window=tag,web=name,part=part,t=r['t'],**spatial(r,part)))
            dims.append(dict(window=tag,web=name,**spec(rr)))
        a,b,c,e=[r['hump'] for r in dims[-4:]]
        dif=np.array([c,e])-(a+b)/2
        print(tag,'spectral', 'same' if max(abs(dif))<=.30 and max(c,e)<4.5 else 'different' if max(dif)>.50 or max(c,e)>5 else 'unclear')
        for r in dims[-4:]:print(r['web'],*[round(float(v),4) for v in list(r.values())[2:]])
        for part in [2,0,1]:
            for name in par:
                f=[r for r in frames if (r['window'],r['part'],r['web'])==(tag,part,name)]
                table.append(dict(window=tag,web=name,part=part,**{k:np.mean([r[k] for r in f]) for k in list(f[0])[4:]}))
            back=max(abs(v['q90']) for v in table[-4:-2])
            for v in table[-4:]:
                v['call']=decide(v,back)
                if part==2 or v['web']=='H4': print(v['web'],part,*[round(v[k],2) for k in keys+['change','near','far','raw10','raw90']],v['call'])
    if save:
        assert len(seen)==32
        output('distance_by_frame.csv',frames)
        output('distance.csv',table)
        output('peaks.csv',dims)
    return frames,table,dims
if __name__=='__main__':
    import sys
    analyze('--save' in sys.argv)
