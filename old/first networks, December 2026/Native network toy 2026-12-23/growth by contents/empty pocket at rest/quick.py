import sys
a=sys.argv[1:];sys.argv=['x','.04','1','60','9','1',a[0]];src=open('solid.py').read().split("R0[:]=0;X=X0+sg*n")[0];exec(src);R0[:]=0;FIT[0]=0
if a[1]=='line':
    o=ev(X0);J=o['J'].toarray();r=rr(o,0.);U,S,_=np.linalg.svd(J@J.T);z=S<1e-16*0+1e-10*S[0];p=U.T@r;print('perfect cages, first order: imbalance %.3f, part no small change can remove %.3f'%(np.linalg.norm(r),np.linalg.norm(p[z])))
    # irregular start: size of change needed
    FIT[0]=1;X,o,k=rest(X0+.03*n,ev(X0+.03*n),0.,80);FIT[0]=0;o=ev(X);r=rr(o,0.);J=o['J'];
    for lam in (1e-3,1e-5,1e-7):
        dx=-sol(J,r,lam);print('  irregular cages, first order: left %.3f with largest corner move %.2f'%(np.linalg.norm(r+J@dx),abs(dx).max()))
else:
    X=np.load(a[1]);o=ev(X);t=time.time();Y,o2,k=rest(X,o,0.,60);print('polish',k,'|R| %.2e all %.1e'%(np.linalg.norm(o2['R']),abs(rr(o2,0)).max()),'volumes %.3f..%.3f total %.2f bend %.2f..%.2f %.0fs'%(o2['v'].min(),o2['v'].max(),o2['v'].sum(),o2['d'].min(),o2['d'].max(),time.time()-t));np.save('polish.npy',Y)
