import sys
sys.argv=['x','.04','1','60','9','1','1'];src=open('solid.py').read().split("R0[:]=0;X=X0+sg*n")[0];exec(src);R0[:]=0;FIT[0]=0
o=ev(X0);J=o['J'].toarray();r=rr(o,0.);U,S,_=np.linalg.svd(J@J.T);z=S<1e-10*S[0];p=U[:,z]@(U[:,z].T@r);R=o['R'];b=p[:nR]
for val in sorted(set(np.round(R,3))): print('points with imbalance',val,'count',(np.round(R,3)==val).sum(),'blocked part %.3f..%.3f'%(b[np.round(R,3)==val].min(),b[np.round(R,3)==val].max()))
