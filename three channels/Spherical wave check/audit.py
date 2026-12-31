from spherical import *
root=Path('C:/cdt_phase_test/ordinary3_Grown32k01/measurement')
pids=(312558,332639)
times=(110000,140000,170000,200000)
def get(pid,sw):
    i=pids.index(pid)
    home=root/f'block_{sw:08d}'
    info=json.loads((home/'verified.json').read_bytes())
    assert info['epoch']==sw
    row=info['items'][i];q=row['state']
    f=home/f'{i}.npz'
    assert row['file']==f.name and q['id']==i and row['sha256']==sha(f)
    with np.load(f) as z:
        v=z['p'][:,1:6].copy();t=z['v'][:,1].copy()
    assert np.bincount(t).tolist()==q['nv'] and v.shape==(q['N4'],5)
    tm=t[v];low=np.where(np.ptp(tm,1)>1,tm.max(1),tm.min(1))
    bot=tm==low[:,None]
    assert np.all(bot|(tm==(low[:,None]+1)%40))
    take=bot.sum(1)==4
    layer=low[take]
    assert (2*np.bincount(layer)).tolist()==q['V']
    T=np.sort(v[take][bot[take]].reshape(-1,4),axis=1)
    center=int(np.argmax(q['V']))
    tri=[(center+j)%40 for j in [-1,0,1]]
    data=[];links=[]
    for k in tri:
        ids=np.flatnonzero(t==k)
        tet=np.searchsorted(ids,T[layer==k])
        assert np.array_equal(ids[tet],T[layer==k])
        assert len(np.unique(tet))==len(ids)
        data.append(tet)
        if len(data)==3:break
        up=np.flatnonzero(t==(k+1)%40)
        h=v[low==k]
        a,b=np.triu_indices(5,1)
        pairs=np.vstack([h[:,[l,r]] for l,r in zip(a,b)])
        e=pairs[t[pairs[:,0]]!=t[pairs[:,1]]]
        e[t[e[:,0]]!=k]=e[t[e[:,0]]!=k,::-1]
        e=np.unique(e,axis=0)
        assert np.all(t[e[:,0]]==k) and np.all(t[e[:,1]]==(k+1)%40)
        links.append(np.c_[np.searchsorted(ids,e[:,0]),np.searchsorted(up,e[:,1])])
    return data,links,dict(parent=pid,sweep=sw,source=row['sha256'],layers=tri)
def main():
    ref=json.loads((here/'controls.json').read_bytes())['stats']['response'][-1]
    assert sha(root/'block_00200000/verified.json')=='2c70bc4524c78d2fa4740b2a5fdc1d0406d6bf405bd75d5aa4e5e7887b9b1b43'
    for sw in times:
        for pid in pids:
            guard.gate();data,links,info=get(pid,sw)
            coords=[];passed=True
            for k,T in enumerate(data):
                f=here/f"slice_{pid}_{sw}_{k}.json"
                X,E,stats=chart(T)
                coords.append(X)
                if f.exists():
                    row=json.loads(f.read_bytes())
                    assert row['source']==info['source']
                else:
                    stats.update(topology(X,T,E))
                    guard.gate()
                    try:
                        stats.update(response(X,E))
                        stats['minimum']=stats['response'][-1]/ref
                        stats['response_ok']=bool(stats['minimum']>=.8 and stats['condition'] is not None and stats['condition']<=1.5)
                    except AssertionError as exc:
                        stats.update(failed_template=str(exc),response_ok=False)
                    row=dict(**info,k=k,**stats);put(f,row)
                passed &= row['chart_ok'] and row['response_ok']
                print(pid,sw,k,'degree',row['degree'][0],'inverted',round(row['inverted'],3),'g2',row['g2'],'min',round(row.get('minimum',-1),4),'cond',round(row.get('condition') or -1,2),'MiB',guard.mem(),flush=True)
            pairs=[transport(coords[k],coords[k+1],e,sw+pid+k) for k,e in enumerate(links)]
            put(here/f'transfer_{pid}_{sw}.json',dict(**info,pairs=pairs,triplet=bool(passed and all(r['transport_ok'] for r in pairs))))
            print('transport',[(round(x['dot'],3),round(x['stability'],3)) for x in pairs],flush=True)
if __name__=='__main__':
    job=guard.limit()
    main()
