import numpy as np,json,os,psutil
from collections import defaultdict
from pathlib import Path
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
z=json.load(open('coeffs.json'))
deg=np.array(z['order'])
cols=[s+str(i) for s in ['soft','hard','only'] for i in range(3,9)]
coef=np.array([np.array(z[s]['w'])*(deg<=i) for s in ['soft','hard','only'] for i in range(3,9)]).T
def load(name):
    out=[]
    for r in map(json.loads,open('fast'+name+'.jsonl')):
        n,u,p,d=np.array(r['meta']).T
        w=np.array(r['counts'])@coef
        assert n.sum()>0
        mask=n>.35*n.max(); interior=mask&np.roll(mask,1)&np.roll(mask,-1)
        out.append(dict(t=r['t'],n=n,u=u,p=p,d=d,w=w,mask=mask,inside=interior,N=int(n.sum()),U=int(u.sum()),W=w.sum(0)))
    return out
def summary(diff,extra):
    if not len(diff):return dict(m=0)
    d=np.array(diff)
    return dict(m=len(d),mean=dict(zip(cols,d.mean(0).tolist())),sd=float(d[:,5].std()),median=float(np.median(d[:,5])),frac_pos=float(np.mean(d[:,5]>0)),extras=np.mean(extra,axis=0).tolist())
def pair(lo,hi,kind='whole'):
    def keys(data):
        vals=defaultdict(list)
        for row in data:
            if kind=='whole':
                vals[row['N']].append((row['t'],row['W'],row['U'],row['p'].max(),row['d'].max()))
            else:
                for k in np.flatnonzero(row['mask']):
                    key=row['n'][k] if kind=='slice' else (row['n'][k],row['u'][k])
                    vals[key].append((row['t'],row['w'][k],row['u'][k],row['p'][k],row['d'][k]))
        return vals
    a=keys(lo);b=keys(hi);D=[];ex=[];matches=[]
    for key in sorted(set(a)&set(b)):
        x,y=a[key],b[key]
        # one-to-one closest available sweep, no repeated observation within a comparison
        while x and y:
            _,i,j=min((abs(r[0]-s[0]),i,j) for i,r in enumerate(x) for j,s in enumerate(y))
            u=x.pop(i);v=y.pop(j)
            D.append(v[1]-u[1])
            ex.append([int(v[2]-u[2]),np.log(v[3]/u[3]),np.log(v[4]/u[4])])
            if kind=='whole':matches.append([int(key)*2,u[0],v[0],float(D[-1][5]),int(v[2]-u[2])])
    x=summary(D,ex)
    if matches:x['pairs']=matches
    return x
def balanced(lo,hi):
    # largest same-length subsets with exactly equal sums of N41. Prefer closest-to-complete subsets by minimizing discarded time index sum.
    def sets(rows):
        d={(0,0):0}
        for i,r in enumerate(rows):
            for (n,k),mask in list(d.items())[::-1]:
                key=(n+1,k+r['N'])
                if key not in d:d[key]=mask|(1<<i)
        return d
    a,b=sets(lo),sets(hi)
    n,k=max(set(a)&set(b))
    if not n:return dict(m=0)
    x=[r for i,r in enumerate(lo) if (a[n,k]>>i)&1]
    y=[r for i,r in enumerate(hi) if (b[n,k]>>i)&1]
    u=np.mean([r['W'] for r in y],axis=0)-np.mean([r['W'] for r in x],axis=0)
    return dict(m=n,total=2*k,mean=dict(zip(cols,u.tolist())),U=float(np.mean([r['U'] for r in y])-np.mean([r['U'] for r in x])),lo=[r['t'] for r in x],hi=[r['t'] for r in y])
def compare(a,b):
    lo=load(a);hi=load(b)
    s=len(lo)//2
    return dict(whole=pair(lo,hi),balanced=balanced(lo,hi),early=balanced(lo[:s],hi[:s]),late=balanced(lo[s:],hi[s:]),slice=pair(lo,hi,'slice'),both=pair(lo,hi,'both'))
def report(a,b):
    r=compare(a,b)
    print(a,b,'higher minus lower, n, soft 3/6/7/8, hard, exclusion, dN0, dlnP,dlnD',flush=True)
    for k,x in r.items():
        if x['m']:
            print(k,x['m'],*(round(x['mean'][s],5) for s in ('soft3','soft6','soft7','soft8','hard8','only8')),np.round(x.get('extras',[x.get('U')]),4),round(x.get('sd',0),3))
        else: print(k,0)
    return r
if __name__=='__main__':
    import sys
    res={}
    for x,y in [('32_1','32_2'),('16_1','16_2'),('H1','H3'),('H2','H3'),('H1','H4'),('H2','H4'),('H1','H2')]:
        if y in sys.argv[1:] or len(sys.argv)==1:res[x+'-'+y]=report(x,y)
    if len(sys.argv)==1:
        with open('comparison.json','x') as f:json.dump(res,f,indent=2)
