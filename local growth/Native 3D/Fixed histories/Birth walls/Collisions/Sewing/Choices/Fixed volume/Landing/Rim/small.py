from shift import *
from pairs_test import dataset
def small(n):
    g=gather(n);p=g['pi'];t=g['T'];u=g['unit']
    den=np.bincount(p.ravel());num=np.bincount(p.ravel(),np.tile(j-i,len(p))).astype(int)
    tags=u*3
    for ix in range(1,5):tags[(u<0)&(t==ix+2)&(num==ix*den)]=-ix-1
    f=p[(tags[p]!=-3).all(axis=1)] if False else p
    ok=((u>=0)|(tags!=-3)|(num==2*den)&(t==4))
    sel=np.flatnonzero(ok[p].all(axis=1)&(u[p]<0).any(axis=1))
    forms=Counter();ids={}
    for k in sel:
        row=p[k]
        v=tuple(tags[row].tolist()),tuple(t[row].tolist())
        forms[v]+=1;ids[v]=k
    data=[]
    for (s,h),cnt in sorted(forms.items()):
        k=ids[s,h];idx=p[k]
        print(cnt,s,h,flush=True)
        data.append(dict(q=s,ticks=h,count=cnt,points=g['V'][k].tolist(),unit=u[idx].tolist(),rank_sum=num[idx].tolist(),incidence=den[idx].tolist()))
    with (here/datetime.now().strftime('small_'+str(n)+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(data,f,indent=1)
if __name__=='__main__':small(5)
