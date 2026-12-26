from accelerate import corrected
from screen import *
def permutation(g):
    n=g.n
    p=np.stack(np.unravel_index(g.parent,(n,)*3),axis=1)
    parts=[]
    for start,X in [(0,A),(g.N,B)]:
        new=(3*p+X[g.sub])%(3*n)
        ids=np.ravel_multi_index(new.T,(3*n,)*3)
        order=np.argsort(ids)
        assert np.array_equal(ids[order],np.arange(g.N))
        parts.append(order+start)
    return np.concatenate(parts)
def handoff(g,z):
    assert g.mask.all()
    ix=permutation(g)
    n=3*g.n
    op=Update(coeff());b=make(op,np.zeros((n,)*3,bool))
    assert np.array_equal(np.sort(g.adj[ix],axis=1),np.sort(ix[b.adj],axis=1))
    assert np.allclose(g.factor[ix,None]*g.w[ix],b.factor[:,None]*b.w)
    old=3*g.pos[ix]
    offset=(old-b.pos+n/2)%n-n/2
    off=offset@F.T
    # Keep old relaxed positions in the new chart and carry the offsets forward.
    op.prev=(b.mask.copy(),b.anchor.copy(),off)
    b.pos+=offset
    zz=np.ascontiguousarray(z[:,ix])
    rel=np.max(np.abs(lap(g,z[0])[ix]-lap(b,zz[0])))
    oldV=g.vol@(z[0]**2)/(2*g.n**3)
    newV=b.vol@(zz[0]**2)/(2*n**3)
    assert rel<1e-8 and abs(newV/oldV-1)<1e-12
    return op,b,zz,dict(force=rel,volume=abs(newV/oldV-1),carried_offset=np.max(abs(off)))
def run(n,vac):
    seed=1291;rng=np.random.default_rng(seed)
    op=Update(coeff());g=make(op,np.zeros((n,)*3,bool))
    z=initial(g.pos/n,'mixed')
    thresholds=[.34+.69*rng.random((n*3**i,)*3) for i in range(2)]
    layer=0;rows=[];jumps=[];reset=None;due=[];steps=0
    for k in range(13):
        if k:
            steps+=50;evolve(g,z,50,vac,1.)
            assert z[0].min()>.8
        while k:
            s=g.anchor;h=np.log(z[0,s]*z[0,s+g.N]).reshape(g.mask.shape)/3
            new=g.mask|(h>=thresholds[layer]+layer*np.log(3))
            if np.any(new!=g.mask):
                bef=measure(g,z,vac,1.)
                g,z=corrected(g,z,op,new,'accel')
                aft=measure(g,z,vac,1.)
                jumps.append(dict(t=k/4,level=layer,before=bef,after=aft,dE=aft['energy']-bef['energy'],dV=(aft['scale']/bef['scale'])**3-1))
            if layer==1:break
            if g.mask.all():
                op,g,z,reset=handoff(g,z);reset['time']=k/4;layer=1;continue
            # Even an upper bound below the least threshold excludes early second activations.
            upper=2*np.log(z[0].max())/3-np.log(3)
            due.append(dict(t=k/4,max_log=upper,possible=bool(upper>=.34)))
            if upper>=.34:
                # Check actual A/B fine pairs, including those spanning old blocks.
                shape=(n*3,)*3
                p=np.stack(np.unravel_index(g.parent, (n,)*3),axis=1)
                idx=g.mask.ravel()[g.parent];values=[]
                for s0,X in [(0,A),(g.N,B)]:
                    field=np.full(shape,np.nan)
                    field[tuple(((3*p[idx]+X[g.sub[idx]])%(3*n)).T)]=z[0,s0:s0+g.N][idx]
                    values.append(field)
                due[-1]['due_active']=np.count_nonzero(np.log(values[0]*values[1])/3>=thresholds[1]+np.log(3))
            break
        row=measure(g,z,vac,1.);row.update(t=k/4,level=layer)
        rows.append(row);print(n,vac,k,row['sites'],round(row['scale'],4),round(row['h'],5),flush=True)
    return dict(n=n,vac=vac,seed=seed,steps=steps,reset=reset,early=due,rows=rows,jumps=jumps)
if __name__=='__main__':
    o=dest('repeat')
    for n,v in [(7,0),(7,3),(9,3)]:
        d=run(n,v);write(o/f'w{n}vac{v}.json',d)
