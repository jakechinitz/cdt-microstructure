from sew import *
import csv,gc
from datetime import datetime
def write(path,rows):
    with path.open('x',newline='') as f:
        tab=csv.DictWriter(f,fieldnames=list(rows[0]))
        tab.writeheader();tab.writerows(rows)
def checkhalf(b,L):
    mother=Counter();half=Counter()
    for f,p in b.w.P:
        if b.t[f[0]]<L:
            h=tuple(b.t[v]-b.t[f[0]] for v in f)
            half[h]+=1
            for i in range(5):
                u=f[:i]+f[i+1:]
                if b.t[u[0]]>=L:mother[u]+=1
    assert len(mother)==24*b.m**3 and max(mother.values())==1
    patterns={tuple(b.chart[x] for x in f) for f in mother}
    assert len(patterns)==len(mother)
    for p in patterns:
        assert sorted(tuple((x-y)%b.m for x,y in zip(a,c)) for a,c in zip(p[1:],p))==sorted(tuple(int(k==i) for i in I) for k in I) or all(sum((x-y)%b.m for x,y in zip(a,c))==1 for a,c in zip(p[1:],p))
    # A seam consists of every ordered three-step path with distinct axes.
    expected=set()
    for a in b.at[L]:
        for p in perms:
            x=b.chart[a];f=[x]
            for i in p[:3]:
                x=tuple(y%b.m for y in shift(x,i))
                f.append(x)
            expected.add(tuple(f))
    assert patterns==expected
    return half
def suite(n,out):
    b=Block(n,[(0,0,0,8)],max(38,6*n+10));m=b.m
    flag=certify_pole(b,b.end)
    # Include the whole changed region with a clean collar at either end.
    raw=[score(b.w,b.t,4,b.end+4,k) for k in [4,3]]
    assert all(z['extent'][0]>4 and z['extent'][1]<b.end+4 for z in raw)
    data=[];duration=[]
    for L in range(b.end,b.end+m):
        rows=count(b,L)
        for r in rows:
            r['weight_num']=1;r['weight_den']=r['C']
        avg=sum(r['passed']*r['orbit'] for r in rows)/(m**3*4*n**3)
        assert abs(avg-(n/m)**3)<1e-12
        duration.append(dict(L=L,total_ticks=2*L+3,phase=phase(b,L),classes=len(rows),best=max(r['passed'] for r in rows),perfect=sum(r['orbit'] for r in rows if r['lost']==0),avg=avg))
    # Use the best aligned seam when possible. Also check one other duration directly.
    L=max(duration,key=lambda x:x['best'])['L']
    half=checkhalf(b,L)
    rows=sorted(count(b,L),key=lambda z:z['lost'])
    for i,r in enumerate(rows):
        s=Sewn(b,L,r['delta'])
        assert s.wire_plan()==r['passed'] and s.total==4*m**3
        assert len(s.P)==2*sum(half.values())
        if n==4 or i in (0,len(rows)-1):r.update(s.recovery())
        if i in (0,len(rows)-1):
            a=s.audit()
            if n==4:
                # Full re-evaluation of both glued histories. Exact equality of
                # simplex pattern counts already makes their volumes identical.
                for k,z in zip((4,3),raw):
                    y=score(s,s.t,4,s.F-4,k)
                    assert abs(y['lnW']-2*z['lnW'])<1e-7
                    r['lnW'+str(k)]=y['lnW']
            r.update(a)
        data.append(r);del s
    # A second real gluing with a different clock phase.
    alt=next(x for x in duration if x['L']!=L)
    altrow=max(count(b,alt['L']),key=lambda x:x['passed'])
    altsew=Sewn(b,alt['L'],altrow['delta'])
    assert altsew.wire_plan()==altrow['passed']
    altrow.update(altsew.audit())
    report=dict(b.info(),pole_flag=flag,raw=raw,phase_scan=duration,gluing=data,different_duration=altrow)
    for k in [4,3]:
        x=next(x for x in raw if x['memory']==k)
        # Equal boundary geometry and duration. Volume fugacity set to 1.
        # Ratio at a single pair of marked transition times.
        x['pair_vs_flat']=n**3*m**3*math.exp(2*x['lnW'])
        x['pair_volume']=2*sum(shape(h,k)[2]*a for h,a in half.items())
        x['flat_volume']=2*L*24*n**3*shape((0,1,2,3,4),k)[2]
    with (out/f'width{n}.json').open('x') as f:json.dump(report,f,indent=2)
    print(n,b.end,L,len(data),duration,[z['pair_vs_flat'] for z in raw],flush=True)
    return report
if __name__=='__main__':
    out=here/datetime.now().strftime('results_%Y%m%d_%H%M%S_%f')
    out.mkdir()
    print(out)
    for n in (4,3,5):
        suite(n,out)
        gc.collect()
