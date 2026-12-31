from density import *

def more():
    job=guard.limit()
    rows=[]
    for i in range(2):
        for k in range(100000,200000,10000):
            guard.gate()
            q,v,hot,s,origin=load(k,i)
            size=np.array(list(map(len,s)))
            top=size>=size.max()*.35
            for lag in [5000,10000]:
                _,w,_,u,dest=load(k+lag,i)
                rem=np.array([len(a&b) for a,b in zip(s,u)])
                lost=1-rem/size
                rows.append(dict(parent=[312558,332639][i],sweep=k,lag=lag,vertex=1-len(v&w)/len(v),hotremain=len(hot&w),tet=1-rem.sum()/size.sum(),passed=int(sum(lost>.9)),allbulk=bool(np.all(lost[top]>.9)),minbulk=min(lost[top]),source=origin,second=dest,each=lost))
    put(here0/'turnover_lags.json',rows)
    for lag in [5000,10000]:
        r=[x for x in rows if x['lag']==lag]
        print(lag,[(k,round(np.mean([x[k] for x in r]),5)) for k in ('vertex','hotremain','tet','passed','minbulk','allbulk')],sum(x['passed']==40 for x in r),sum(x['passed']>=39 for x in r),min(x['hotremain'] for x in r))
if __name__=='__main__':more()
