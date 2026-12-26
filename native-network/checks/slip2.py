# 4. cost of squeezing along a slip: link b drifts from b to b+a, volume fixed. fixed links against links that re-link at the end
from strength import *
q=grid(8);import numpy as np
for c,nm in ((1/np.sqrt(15),'most even web'),(1/3,'tick 1/3')):
    E=Emat(c);E=E/abs(np.linalg.det(E))**.25
    def F(t):
        X=E.copy();X[1]=E[1]+t*E[0];return f(X@X.T,q)
    f0=F(0);old=[F(t)-f0 for t in (0,.25,.5,.75,1,1.5,2)];new=[F(t-1)-f0 for t in (0,.25,.5,.75,1,1.5,2)]
    print(nm,'\n  slip 0 .25 .5 .75 1 1.5 2\n  links kept      ',np.round(old,3),'\n  links after slip',np.round(new,3))
