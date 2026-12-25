# Empty space, k pockets (10 cells, +4 loops each). Same two terms, size term with each sign.
import numpy as np
from scipy.linalg import eigh_tridiagonal
c=39.6353/4;e=4*.26893
print("start cells | reward reading: average pockets, share of pocket cells (ladder cut at 400) | balance reading: average pockets, share | least contents that balances")
for N in (128,1024,8192,65536,524288):
    k=np.arange(401.);h=c*(N+10*k[:-1]+5)/100;d=np.zeros(401);d[:-1]+=h;d[1:]+=h
    w,v=eigh_tridiagonal(d+e*k,-h,select='i',select_range=(0,0));q=v[:,0]**2;b=(q*k).sum()
    w2,v2=eigh_tridiagonal(d-e*k,-h,select='i',select_range=(0,0));q2=v2[:,0]**2;r=(q2*k).sum()
    print(N,"| %.1f %.4f | %.2f %.5f | %.3f"%(r,10*r/(N+10*r),b,10*b/(N+10*b),w[0]))
