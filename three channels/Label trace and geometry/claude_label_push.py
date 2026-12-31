import numpy as np,glob,os,time
H=os.path.expanduser('~/mnt/');F={3:.02166,4:-.00331,5:.00052,6:-.000081,7:.000013}
t0=time.time()
def frame(f):
    out=[]
    for i in(0,1):
        z=np.load(f+'/%d.npz'%i);v=z['v'];p=z['p'][:,1:6].astype(np.int64);T=v[:,1]%40;pt=np.sort(p,1);t=T[pt];n=len(v)
        occ=np.bincount(p.ravel(),minlength=n)
        S=[]
        for k in range(5):
            idx=[a for a in range(5) if a!=k];m=(t[:,idx]==t[:,idx[:1]]).all(1);S.append(pt[m][:,idx])
        S=np.unique(np.concatenate(S),axis=0) # space tetrahedra
        L=T[S[:,0]];E=np.concatenate([S[:,[a,b]] for a in range(4) for b in range(a+1,4)])
        u,c=np.unique(E[:,0]*n+E[:,1],return_counts=True);el=T[u//n]
        w=np.zeros(40)
        for q,x in F.items():w-=x*np.bincount(el[c==q],minlength=40)
        N=np.bincount(L,minlength=40);n3=np.bincount(el[c==3],minlength=40);nv=np.bincount(T,minlength=40)
        big=np.array([occ[T==s].max() for s in range(40)]);out.append((N,nv,n3,w,big))
    return out
for nm,d,lo in(('16k','ordinary3_Fresh16k01/measurement',0),('32k','ordinary3_Grown32k01/measurement',0)):
    B=sorted(glob.glob(H+d+'/block_*'))[lo:-1];B=B[::max(1,len(B)//45)]
    R=[]
    for b in B:
        try:R.append(frame(b))
        except Exception as e:print('skip',b[-8:],repr(e)[:60])
        if time.time()-t0>(65 if nm=='16k' else 150):break
    A=np.array(R,float);print(nm,A.shape,'sec %.0f'%(time.time()-t0),flush=True)
    for i in(0,1):
        N,nv,n3,w,big=[A[:,i,k] for k in range(5)];m=N>=.35*N.max(1,keepdims=True)
        X=np.column_stack([np.ones(m.sum()),N[m],nv[m],np.log(big[m])]);y=w[m];s=[]
        for h in(slice(None),slice(0,len(N)//2),slice(len(N)//2,None)):
            mm=m[h];Xh=np.column_stack([np.ones(mm.sum()),N[h][mm],nv[h][mm],np.log(big[h][mm])]);s.append(np.linalg.lstsq(Xh,w[h][mm],rcond=None)[0][3])
        lw=w.sum(1);G=np.array([np.log(big[t][m[t]]).mean() for t in range(len(N))]);c=lambda a,b:np.cov(a,b)[0,1]
        al=[]
        for k in range(20):
            z=np.random.default_rng(k).integers(0,len(G)//5,len(G)//5);ii=np.concatenate([np.arange(q*5,q*5+5) for q in z]);al.append(c(G[ii],lw[ii]))
        print(' web %d order-3 share of edges %.3f | lnweight per cell %.4f, spread between frames %.2f | (a) slope on log busiest %.3f (halves %.3f %.3f) | (b) shift of log busiest %+.3f +- %.3f'%(i+1,n3.sum()/(N.sum()+nv.sum()),lw.sum()/N.sum(),lw.std(),s[0],s[1],s[2],c(G,lw),np.std(al)),flush=True)
