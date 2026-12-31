from pathlib import Path
import json,csv,sys
import numpy as np
import analyze as orig
def call(x,y):
    if abs(x)<6:return 'below threshold'
    return 'washes out' if 3*abs(y)<abs(x) else 'stays' if 3*abs(y)>2*abs(x) else 'unclear'
def radii(a,part,k):
    h=np.asarray(a)
    h=h.sum(0) if part==2 else h[part]
    assert h.sum()==(64 if part==2 else 32)*(k-1) and not h[0]
    c=np.cumsum(h)
    t=c[-1]*np.array([.1,.9])
    j=np.searchsorted(c,t)
    return j-.5+(t-c[j-1])/h[j]
def metrics(r,part=2):
    n=np.array(r['mass'])
    active=20*n>=7*n.max()
    ok=active & np.roll(active,1) & np.roll(active,-1)
    assert set(map(int,r['h']))==set(np.flatnonzero(active)) and ok.sum()>0
    z=np.full((len(n),4),np.nan)
    for t,q in r['h'].items():
        k=int(t)
        z[k]=np.r_[radii(q[0],part,n[k]),radii(q[1],part,n[k])]
    def alt(y):
        log=np.log(y)
        return 100*((log-(np.roll(log,1,0)+np.roll(log,-1,0))/2)*((-1.)**np.arange(len(n)))[:,None])[ok].mean(0)
    peak=alt(np.array(r['O'])[:,None])[0]
    sign=np.sign(peak);assert sign
    a,b,c,d=sign*alt(z/np.cbrt(n[:,None]))
    u,v,x,y=sign*alt(z)
    assert abs((v-b)-(y-d))<1.e-8
    return dict(inside10=a,inside=b,through10=c,through=d,
        raw_inside=v,raw_through=y,ratio=abs(d/b),verdict=call(b,d),
        parity=int(sign),peak=abs(peak),layers=int(ok.sum()),pairs=int(64*sum(n[active]-1)),
        hops_in=z[ok,1].mean(),hops_out=z[ok,3].mean())
def analyze(save=False):
    vals=[];sums=[]
    print('Low B 180k independent origins',metrics(json.load(open('lowb_check.json'))))
    for tag in ['primary','repeat']:
        for r in orig.get(tag):
            name=r['name'];t=r['t']
            path=Path(f'paired_{name}_{t}.json')
            if not path.exists():continue
            rr=json.load(path.open())
            assert all(rr[k]==r[k] for k in ('hash','sw','n','N41','mass','O','name','t'))
            prev=orig.spatial(r)['q90']
            for part in (2,0,1):
                z=metrics(rr,part)
                mult=orig.par[name]*z['parity']
                vals.append(dict(window=tag,web=name,t=t,part=part,**z,
                      fixed_in=z['inside']*mult,fixed_out=z['through']*mult,earlier=prev,hash=rr['hash']))
        for name in ('H4','H3','H1','H2'):
            for part in (2,0,1):
                w=[v for v in vals if (v['window'],v['web'],v['part'])==(tag,name,part)]
                if len(w)!=4:continue
                def avg(k,ab=False):
                    row=np.array([v[k] for v in w])
                    return np.mean(abs(row) if ab else row)
                x,y=avg('inside',True),avg('through',True)
                m=dict(window=tag,web=name,part=part,inside_abs=x,through_abs=y,
                       ratio=y/x,verdict=call(x,y))
                for k in ('inside10','through10','inside','through','fixed_in','fixed_out','earlier',
                          'raw_inside','raw_through','peak','hops_in','hops_out'):
                    m[k]=avg(k)
                for k in ('washes out','unclear','stays','below threshold'):
                    m[k]=sum(v['verdict']==k for v in w)
                m['raw_abs']=avg('raw_through',True)
                sums.append(m)
                if part==2:
                    print(tag,name,'abs',round(x,2),round(y,2),round(y/x,3),m['verdict'],'signed',
                        round(m['inside'],2),round(m['through'],2),'unscaled',round(m['raw_abs'],2))
                    print(' ',[(round(v['inside'],2),round(v['through'],2),v['verdict']) for v in w])
    if save:
        assert len(vals)==96 and len(sums)==24 and len(set(v['hash'] for v in vals))==32
        orig.output('route_frames.csv',vals);orig.output('route_summary.csv',sums)
    return vals,sums
if __name__=='__main__':analyze('--save' in sys.argv)
