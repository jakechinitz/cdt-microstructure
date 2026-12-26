from landing import *
def resolve(g,mode='claude',m=.03):
    free=g['unit']<0
    s=np.where(free,g['seed'],g['unit']/3)
    if mode in ('min','boundedMin'):s[free]=g['full'][free]/3
    U=D if mode=='claude' else C
    act=free[g['pi']].any(axis=1);pi=g['pi'][act]
    t=g['T']**2/9
    def loss(x):
        s[free]=x;G=np.zeros_like(s);total=0.
        for sign,k in [(1,0),(-1,1)]:
            a=gram((s+sign*t)[pi],U)
            lam=np.linalg.eigvalsh(a)[:,k]
            idx=lam<m
            if not idx.any():continue
            h=m-lam[idx]
            total+=h@h
            vec=np.linalg.eigh(a[idx])[1][:,:,k]@U
            G+=np.bincount(pi[idx].ravel(),(2*h[:,None]*vec[:,i]*vec[:,j]).ravel(),minlength=len(s))
        return total,G[free]
    r=minimize(loss,s[free],method='L-BFGS-B',jac=True,bounds=[(0,None)]*int(sum(free)) if mode.startswith('bounded') else None,options={'maxiter':65,'maxcor':30})
    s[free]=r.x
    return s,float(r.fun),int(r.nit)
def score(g,s):
    t=g['T']**2/9;L=g['L'];pi=g['pi'];tt=g['tt'];V=g['V']
    nv=len(tt);ue=s+t
    base=shape(regs,lengths[0])[2]
    P=np.zeros(L+3);V4=0.;weights=[]
    K=[];A=[];angle=[]
    for h in range(0,len(pi),9000):
        a=pi[h:h+9000];v=V[h:h+9000]
        U=gram(ue[a]);G=gram((s-t)[a])
        vol=np.sqrt(np.linalg.det(U))/(576*base);V4+=vol.sum()
        z=tt[v];dz=(z[:,1:]-z[:,0,None])/3
        grad=-(dz*np.linalg.solve(G,dz[:,:,None])[:,:,0]).sum(axis=1)
        assert min(grad)>0
        f=np.sqrt(-np.linalg.det(G)*grad)/(576*shape(regs,lengths[0])[3])
        # coarea spline, group by tick ranks before summing
        tz=z-z[:,0,None]
        code=np.sum(tz*32**np.arange(5),axis=1)
        for q in np.unique(code):
            mask=code==q
            y=tz[np.argmax(mask)]
            count=np.bincount(z[mask,0],f[mask],minlength=L)
            for k in range(y[-1]):
                b=sum(4*max(0.,k+.5-u)**3/math.prod(int(b-u) for b in y if u!=b) for u in y)
                P[k:k+min(L,L+3-k)]+=b*count[:min(L,L+3-k)]
        inv=B@np.linalg.inv(U)@B.T
        ar=ue[a][:,TE];x,y,b=ar.transpose(2,0,1)
        area=np.sqrt(4*x*y-(x+y-b)**2)/4
        a1,b1=opp.T
        ang=np.arccos(np.clip(-inv[:,a1,b1]/np.sqrt(inv[:,a1,a1]*inv[:,b1,b1]),-1,1))
        vis=(z[:,np.array(tr)[:,0]]>=4)&(z[:,np.array(tr)[:,2]]<L)
        # count turns by incident triangle, and subtract wedges
        key=(v[:,np.array(tr)[:,0]]*nv+v[:,np.array(tr)[:,1]])*nv+v[:,np.array(tr)[:,2]]
        K.append(key[vis]);A.append(area[vis]);angle.append(ang[vis])
    key,idx,inv=np.unique(np.concatenate(K),return_index=True,return_inverse=True)
    deficit=2*np.pi-np.bincount(inv.ravel(),np.concatenate(angle))
    aa=np.concatenate(A)[idx];angular=math.fsum(aa*deficit)
    mask=abs(deficit)>1e-7
    ext=[int(tt[key[mask]//nv//nv].min()),int(tt[key[mask]%nv].max())] if any(mask) else []
    return dict(V=float(V4),A=angular*.04593,raw=angular,extent=ext,bent=int(mask.sum()),profile=np.r_[2*P[1],P[2:L+1],2*P[L+1]].tolist())
def trial(n,spots,label,L,modes):
    g=geometry(n,spots,L)
    diff=[(a,b,v) for a,b,v in g['issues'][0] if len(set(map(radial,v)))>1]
    print(label,'unit vectors',len(g['issues'][0]),'radii',len(diff),diff[:1],flush=True)
    z=dict(label=label,n=n,L=L,unit_vectors=len(g['issues'][0]),unit_conflicts=len(diff),first=diff[:1],free=int(sum(g['unit']<0)),rules={})
    for mode in modes:
        if mode=='old':
            s=np.array([float(fix(int(k),lengths[0])) for k in g['T']])-g['T']**2/9;loss=it=0
        else:s,loss,it=resolve(g,mode)
        e,bad=check(g,s)
        r=dict(loss=loss,it=it,e=e.tolist(),bad=bad.tolist(),negative=int(sum(s< -1e-9)))
        if not any(bad):r.update(score(g,s))
        z['rules'][mode]=r
        print(mode,round(loss,7),it,bad,r['negative'],round(r.get('raw',0),4),round(r.get('V',0),3),r.get('extent'),flush=True)
    return z
if __name__=='__main__':
    fn=folder/datetime.now().strftime('run_%Y%m%d_%H%M%S.jsonl')
    with fn.open('x') as f:
        for ix in map(int,sys.argv[1:]):
            n,Bs,label=cases()[ix] if ix>=0 else (-ix,[o],str(-ix)+str(1-ix))
            z=trial(n,Bs,label,34 if n<6 else 38,['claude','bounded','boundedMin'])
            print(json.dumps(z),file=f,flush=True);gc.collect()
