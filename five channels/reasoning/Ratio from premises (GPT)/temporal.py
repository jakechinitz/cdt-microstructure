from sheet_check import *
s=src[:src.index('    assert np.all((h[y]')]+'''
    assert np.all((h[y]-h[x]-w)%D==0)
    assert (cnt.sum(1)>0).all()
    G=(np.max(g,axis=2)>0).sum(1);J=(np.min(g,axis=2)<0).sum(1)
    typeid=10*np.minimum(G,J)+np.maximum(G,J)
    assert set(typeid)<={12,13,14,22,23}
    hist=np.bincount(typeid,minlength=24)
    mask=s[B]!=0
    base=tt[A[mask]]
    assert (s[A[mask]]==-s[B[mask]]).all()
    past=np.where(s[B[mask]]>0,c[A[mask]],c[B[mask]])
    future=np.where(s[B[mask]]>0,c[B[mask]],c[A[mask]])
    def tip(owners):
        assert len(np.unique(owners))==len(owners)
        return K[owners].sum(1)-base.sum(1)
    pu,fu=tip(past),tip(future)
    assert len(set(past)&set(future))==0
    assert ((typeid<20)==np.isin(np.arange(n),np.r_[past,future])).all()
    assert np.all((h[future]-h[past])%D==1)
    W=len(base)
    def code(t):
        t=np.sort(t,axis=1);return (t[:,0]*40000+t[:,1])*40000+t[:,2]
    faces=np.concatenate([code(base[:,list(ax)]) for ax in combinations(range(4),3)])
    ids=np.tile(np.arange(W),4)
    order=faces.argsort();a0,a1=order[::2],order[1::2];keys=faces[a0]
    assert np.all(keys==faces[a1]) and (np.diff(keys)>0).all()
    i0,i1=ids[a0],ids[a1]
    assert (h[past][i0]==h[past][i1]).all()
    assert (i0!=i1).all()
    extra=np.zeros((2,len(keys)),int)
    for a3 in combinations(range(5),3):
        a,b0,d=a3;e0,e1=sorted(set(range(5))-set(a3))
        spatial=(g[:,a,b0]==0)&(g[:,a,d]==0)&(g[:,b0,d]==0)
        s0=np.sign(g[:,a3,e0].sum(1));s1=np.sign(g[:,a3,e1].sum(1))
        use=spatial&(s0!=0)&(s1!=0)
        assert np.all(s0[use]==s1[use])
        f=code(K[use][:,a3]);idx=np.searchsorted(keys,f);assert np.array_equal(keys[idx],f)
        np.add.at(extra,((s0[use]>0).astype(int),idx),1)
    assert extra.sum()==hist[12]+2*hist[22]+hist[23]
    assert np.array_equal(extra==0,np.stack((pu[i0]==pu[i1],fu[i0]==fu[i1])))
    # Compute the complete incidence of each point across all sheets.
    B0=2*cnt.sum(1)
    A0=np.bincount(np.r_[pu,fu],minlength=len(u))
    R0=np.bincount(K[typeid>=20].ravel(),minlength=len(u))
    assert np.all(deg==A0+B0+R0)
    tags=np.array([np.flatnonzero((home==j)&(deg==m[j]))[0] for j in range(D)])
    p=m.argmax();v=tags[p];assert deg[v]==deg.max()
    def T(U):
        X=U[tags]
        return np.log((X[(p-1)%D]+X[(p+1)%D])/(X[(p-2)%D]+X[(p+2)%D]))
    b=T(B0);a=T(B0+A0);r=T(B0+R0);t=T(deg)
    apex=.5*(a-b+t-r);bridge=.5*(r-b+t-a)
    assert abs(t-b-apex-bridge)<1e-10
    rows=[W,len(keys),np.sum(extra==0),np.sum(extra==1),np.sum(extra>1),extra.max(),extra.sum(),
          deg[v],B0[v],A0[v],R0[v],t,b,apex,bridge,a-b,t-r,r-b,t-a,
          np.sum(pu==v),np.sum(fu==v),cnt[v].astype(bool).sum()]
    return rows
'''
exec(s)
def go2(start):
    base=prev/'production'/(start+'10');rows=[]
    for p in sorted(base.glob('block_*.json')):
        r=json.loads(p.read_text())
        if r['completed']<=66666:continue
        for sw,a in frames([base/r['dir']/('next_%07d.bin'%r['start'])]):
            i=sw-r['end']+r['completed']
            if i>66666:rows.append([i,*inspect_one(a)])
    X=np.array(rows);ref=np.loadtxt(home/(start+'_sheets.csv'),delimiter=',',skiprows=1)
    assert np.array_equal(X[:,0],ref[:,0]) and max(abs(X[:,12]-ref[:,8]))<1.e-9
    out='sweep,W,S,direct,one,many,max,extra,deg,base,apex,bridge,T,Tbase,apex_part,bridge_part,apex_first,apex_last,bridge_first,bridge_last,tip_past,tip_future,sheets'
    save(home/(start+'_temporal.csv'),(out+'\n'+''.join(','.join(str(v) for v in r)+'\n' for r in rows)).encode())
    print(start,'frames',len(rows),'sums',X[:,1:6].sum(0),'max',X[:,6].max(),'sides',X[:,3:6].sum(0)/(4*X[:,1].sum()))
    for i,key in enumerate(out.split(',')[7:],7):print(key,stat(X[:,i]))
if __name__=='__main__':
    for start in ['even','hump']:go2(start)
