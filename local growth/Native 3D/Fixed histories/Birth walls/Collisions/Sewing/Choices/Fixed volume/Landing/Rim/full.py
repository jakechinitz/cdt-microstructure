from shift import *
def allforms(n):
    g=gather(n);p=g['pi'];t=g['T'];u=g['unit']
    den=np.bincount(p.ravel());num=np.bincount(p.ravel(),np.tile(j-i,len(p))).astype(int)
    tags=u*3;tags[u<0]=-1
    for ix,(h,f,w) in enumerate([(3,1,1),(4,2,1),(5,3,1),(6,4,1),(4,1,1),(5,2,1),(6,3,1),(7,4,1),(4,4,3),(5,5,2),(6,11,3)]):
        tags[(u<0)&(t==h)&(num*w==f*den)]=-ix-2
    sel=np.flatnonzero((tags[p]!=-1).all(axis=1)&(u[p]<0).any(axis=1))
    forms=Counter();ids={}
    for k in sel:
        row=p[k];v=tuple(tags[row].tolist()),tuple(t[row].tolist())
        forms[v]+=1;ids[v]=k
    data=[]
    for (s,h),cnt in sorted(forms.items()):
        k=ids[s,h];idx=p[k]
        data.append(dict(q=s,ticks=h,count=cnt,points=g['V'][k].tolist(),unit=u[idx].tolist(),rank_sum=num[idx].tolist(),incidence=den[idx].tolist()))
    print(len(data),len(sel))
    with (here/datetime.now().strftime('forms_'+str(n)+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(data,f,indent=1)
if __name__=='__main__':
    for k in sys.argv[1:]:allforms(int(k))
