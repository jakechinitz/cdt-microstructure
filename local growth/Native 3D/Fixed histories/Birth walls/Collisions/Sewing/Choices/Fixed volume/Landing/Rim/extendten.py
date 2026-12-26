from checkten import *
def test(g):
    # Class ID = (elapsed ticks, mean rank gap). Match only these 11,
    # leave every other unanchored edge unconstrained.
    p=g['pi'];count=np.bincount(p.ravel())
    rank=np.bincount(p.ravel(),np.tile(j-i,len(p)))/count
    z=np.round((rank*3*(4-rank)+g['T']**2),6)
    free=g['unit']<0;fixed=~free
    known=[18,28,34,36,25,37,45,49,26.666667,36.25,39.666667]
    classes=[(3,1),(4,2),(5,3),(6,4),(4,1),(5,2),(6,3),(7,4),(4,4/3),(5,2.5),(6,11/3)]
    # Use the actual rank and elapsed tick for each class as recovered from its edges
    # rather than assuming which symmetric root of the chord gives its length.
    tags=label(g,resolve(g)[0])
    mask=[free&(tags==k) for k in known]
    for k,m in zip(known,mask):print(k,set(zip(g['T'][m].tolist(),rank[m].tolist())))
    bins=classes
    groups=[free&(g['T']==t)&np.isclose(rank,r) for t,r in bins]
    Fs=lookup()
    for row in p:
        key=tuple(tags[row])
        if key in Fs:
            for a,k in zip(row,key):
                if free[a]:assert groups[known.index(k)][a]
    done=fixed|np.any(groups,axis=0)
    idx=np.flatnonzero(done[p].all(axis=1)&free[p].any(axis=1))
    sub=p[idx];rep=np.where(fixed,g['unit'],-1)
    print('classes',bins,'determined',len(sub))
    out=[]
    for h,(a,b,c) in enumerate(json.loads(sorted(here.glob('integer_*.json'))[-1].read_text())['psd']):
        v=g['unit']*3
        for val,m in zip(a+b+c,groups):v[m]=val
        D9=v[sub];assert D9.min()>=0
        ev=np.linalg.eigvalsh(gram(D9,C))
        fail=abs(ev[:,0])>1.e-7
        bad=np.linalg.eigvalsh(gram(D9+g['T'][sub]**2,C))[:,0]<=1e-7
        print(h+1,'fail space',sum(fail),'fail EU',sum(bad))
        if (fail|bad).any():
            m=np.flatnonzero(fail|bad)[0];e=sub[m]
            out.append(dict(i=h+1,space=int(sum(fail)),eu=int(sum(bad)),points=g['V'][idx[m]].tolist(),unit=g['unit'][e].tolist(),count=count[e].tolist(),rank_sum=np.rint(rank[e]*count[e]).astype(int).tolist(),ticks=g['T'][e].tolist(),S9=D9[m].tolist()))
    return dict(n=g['n'],bins=bins,known=len(sub),out=out)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        z=test(gather(n))
        with (here/datetime.now().strftime('ext_'+str(n)+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(z,f,indent=1)
