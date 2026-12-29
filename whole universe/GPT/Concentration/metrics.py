from diagnose import *
import sys
sys.path.insert(0,str(base))
from independent import verify2
from analysis_fixed import rhat,save
from validate import verify
from itertools import groupby
names=['thin','warm','spread']
def newdata(r):
    return np.array([read(s.with_suffix('.csv').name)[401:] for s in paths(16000,r)])
def screen(a,group,seed):
    b={'mode':group,'seed':seed}
    for k in ['N4','N0','density','distance','share','noninteger','concentration']:
        b[k]=rhat(a[k])
    print(group,seed,*(round(x,4) for x in list(b.values())[2:]))
    return b
def iat(x):
    x=x-x.mean();c=np.correlate(x,x,'full')[len(x)-1:];c=c/c[0]
    vals=c.reshape(-1,2).sum(1)
    return 2*sum(np.minimum.accumulate(vals).clip(min=0))-1
def per(row,mode,seed,k):
    s=row['share'];v=row['N4'];hi=s>=.19
    runs=[len(list(g)) for x,g in groupby(hi) if x]
    b=dict(mode=mode,seed=seed,start=names[k],volume=v.mean(),distance=row['distance'].mean(),share=s.mean(),high=hi.mean(),runs=len(runs),longest=max(runs,default=0),iat=iat(s),other=((row['concentration']-(s/5)**2)/(1-s/5)**2).mean())
    if mode=='turn':
        moves=np.loadtxt(paths(16000,seed)[k].with_suffix('.moves').name,delimiter=',',dtype=int)
        diff=moves[-1]-moves[399]
        for name,val in zip('sweep attempted found eligible legal short long accepted changed total gain loss'.split(),diff):b[name]=val
    return b
def evaluate():
    results=[];av=[];checks=[]
    for mode in ['turn','prior']:
        z=[]
        for r in [0,1]:
            a=newdata(r) if mode=='turn' else data(16000,r)
            results.append(screen(a,mode,r));z.append(a)
            for k,row in enumerate(a):
                av.append(per(row,mode,r,k))
                if mode=='turn':
                    for i in [8000,16000]:
                        checks.append(verify(paths(16000,r)[k].name+'_'+str(i)))
        results.append(screen(np.concatenate(z),mode,'both'))
        rows=[x for x in av if x['mode']==mode]
        print(mode,[(k,round(float(np.mean([x[k] for x in rows])),5)) for k in ['volume','distance','share','high','runs','longest','iat','other']])
        stats(np.concatenate(z))
    save('screens.csv',results);save('means.csv',av);save('checked.csv',checks)
if __name__=='__main__':evaluate()
