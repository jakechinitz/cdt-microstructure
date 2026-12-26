from rest import *
def fewest(w,t,E):
    out=collections.defaultdict(list)
    for (a,i),b in w.arrows.items(): out[a].append((b,i))
    want=collections.defaultdict(set)
    for a,b in E: want[a].add(b)
    res={};multi=0
    for a,W in want.items():
        fr={a:{(0,0,0,0)}};seen={a};left=set(W);d=0
        while left and d<9 and fr:
            d+=1;new=collections.defaultdict(set)
            for x,S in fr.items():
                for y,i in out[x]:
                    if y in seen: continue
                    for s in S: q=list(s);q[i]+=1;m=min(q);new[y].add(tuple(z-m for z in q))
            for y,S in new.items():
                seen.add(y)
                if y in left: left.discard(y);v=np.array(sorted(S))@n3;multi+=len({tuple(np.round(z,6)) for z in v})>1;res[a,y]=(v.mean(0)**2).sum(),d
            fr=new
        for y in left: res[a,y]=None
    return res,multi
def run(n,TM,spots,fold=False):
    w=History(n,TM,spots);t=w.ticks();V=np.array([v for v,f in w.P]);nv=len(w.pts);tt=np.zeros(nv)
    for a,x in t.items(): tt[a]=x
    ek=np.stack([V[:,i]*nv+V[:,k] for i,k in PR],1);ue,inv=np.unique(ek.ravel(),return_inverse=True);pi=inv.reshape(ek.shape);E=np.stack([ue//nv,ue%nv],1)
    res,multi=fewest(w,t,[tuple(e) for e in E]);T=tt[E[:,1]]-tt[E[:,0]];sp=np.array([-1. if res[tuple(e)] is None else res[tuple(e)][0] for e in E]);none=(sp<0)
    sp[none]=0
    d=(sp+T**2/9)[pi];dr=(sp-T**2/9)[pi]
    keep=(tt[V].max(1)<=TM-5)
    u,first,iv=np.unique(np.round(np.c_[d,dr],6),axis=0,return_index=True,return_inverse=True);iv=iv.ravel()
    G=np.array(gv(jnp.array(d[first])));e=np.linalg.eigvalsh(G);h=np.linalg.eigvalsh(np.array(gv(jnp.array(dr[first]))))
    bad=((e[:,0]<1e-9)|(h[:,0]>-1e-9)|(h[:,1]<1e-9))[iv]&keep
    U=np.array(BM)@np.linalg.inv(G)@np.array(BM).T;key=[];wd=[];ar=[]
    for q,(i,j) in enumerate(OPP):
        a,b,c=TRI[q];an=np.arccos(np.clip(-U[:,i,j]/np.sqrt(np.abs(U[:,i,i]*U[:,j,j])),-1,1));x,y,z=(d[first][:,TE[q,k]] for k in range(3));A=np.sqrt(np.maximum(0,2*(x*y+y*z+z*x)-x*x-y*y-z*z))/4
        key.append((V[:,a]*nv+V[:,b])*nv+V[:,c]);wd.append(an[iv]);ar.append(A[iv])
    k,f,ii=np.unique(np.concatenate(key),return_index=True,return_inverse=True);de=2*np.pi-np.bincount(ii,np.concatenate(wd));ar=np.concatenate(ar)[f]
    lo=tt[k//nv//nv];hi=tt[k%nv];ok=(lo>=4)&(hi<=TM-5);bent=(abs(de)>1e-7)&ok
    return dict(S=round(float((ar*de)[ok].sum()),3),multi=multi,nopath=int((none&(tt[E[:,1]]<=TM-5)).sum()),notreal=int(bad.sum()),shapes=len(u),smallest=round(float(e[:,0][np.unique(iv[keep])].min()),3),bent=(int(bent.sum()),lo[bent].min() if bent.any() else None,hi[bent].max() if bent.any() else None),end=TM-5,maxT=int(T.max()))
if __name__=='__main__':
    for n in (3,4,5,6,7):
        print('one birth',n,'->',n+1,run(n,20+4*n,[(0,0,0,8)]),' %.0fs'%(time.time()-t0),flush=True)
