from curvature import *
def catalog(i,t,v,nbr,l):
    X=pose(((t[v[i]]-l)%40).astype(float))
    bag=[(i,-1,X)]
    taken=set();kept=[]
    for radius in range(3):
        hits={};children=[]
        for j,back,Y in bag:
            for tr in itertools.combinations(range(5),3):
                key=tuple(sorted(v[j,list(tr)]))
                if key in taken:continue
                if key in hits:hits[key]=None
                else:hits[key]=Y[list(tr)]
            if radius==2:continue
            for m,h in enumerate(nbr[j]):
                if h==back:continue
                a,b=np.where(v[j,:,None]==v[h,None,:])
                assert len(a)==4 and m not in a
                r=10-b.sum()
                A=np.empty((5,4));A[b]=Y[a]
                A[r]=unfold(Y[a],Y[m],np.where(t[v[h,r]]==t[v[j,a]],1.,7.))
                children.append((h,j,A))
        taken.update(hits)
        kept.extend(x for x in hits.values() if x is not None)
        bag=children
        y=np.array(kept)
        a=unit(y[:,1]-y[:,0]);b=y[:,2]-y[:,0];b=unit(b-dot(a,b)[:,None]*a)
        s,k,err=measure(a,b)
        U=la.block_diag(1.,np.linalg.qr(np.random.default_rng(931).normal(size=(3,3)))[0])
        assert max(abs(measure(a@U,b@U)[0]-s))<1e-8
        yield dict(rank=k,rows=len(y),smin=s[-1],condition=float(s[0]/s[-1]) if k==5 else None,
                   good=bool(k==5 and s[0]<=10*s[-1]),err=err)
def main():
    res=[]
    for sw in times:
        for idx,pid in enumerate(pids):
            guard.gate()
            meta=json.loads((here/f'transfer_{pid}_{sw}.json').read_bytes())
            f=root/f'block_{sw:08d}'/f'{idx}.npz'
            assert sha(f)==meta['source']
            with np.load(f) as z:p=z['p'];t=z['v'][:,1].copy()
            v=p[:,1:6];nbr=p[:,6:]
            tm=t[v];low=np.where(np.ptp(tm,1)>1,tm.max(1),tm.min(1))
            select=np.flatnonzero(np.isin(low,meta['layers'][:2]))
            rows=[]
            for j in np.random.default_rng(20371+pid+sw).choice(select,size=128,replace=False):
                row=list(catalog(j,t,v,nbr,low[j]))
                c=v[j];l=low[j];bot=tm[j]==l
                order=np.argsort(~bot,kind='stable')
                apex=[set(v[nbr[j,m]]).difference(c).pop() for m in order]
                dt=tuple(int(x) for x in (t[apex]-l+2)%40-2)
                d=tuple(apex.index(x) for x in apex)
                ref=probe(int(bot.sum()),dt,d)[1]
                assert ref['rows']==row[1]['rows'] and abs(ref['smin']-row[1]['smin'])<1e-8
                rows.append(dict(i=int(j),k=int(bot.sum()),rings=row))
            print(pid,sw,[sum(x['rings'][i]['good'] for x in rows) for i in range(3)],guard.mem(),flush=True)
            res.append(dict(parent=pid,sweep=sw,source=meta['source'],samples=rows))
    put(here/'two.json',res)
if __name__=='__main__':
    job=guard.limit()
    main()
