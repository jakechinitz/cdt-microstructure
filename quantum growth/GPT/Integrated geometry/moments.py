"""Compare before and after taking the cube root. Descriptive check after inspecting pair mesh means."""
import numpy as np,csv
from dynamics import exact
from review import read,sub
def check(w,r,N):
    t,x,y,P,obs=exact(48,r,N,True)
    v=x+y+2
    for ti,p,(m,s,edge) in zip(t,P,obs):
        pr=np.bincount(v,weights=p)
        cuts=np.searchsorted(pr.cumsum(),[.1,.5,.9])
        w.writerow([N,r,ti,m,s,edge,*cuts,p@(v>98),p@(v<98),p@np.cbrt(v)/(P[0]@np.cbrt(v)),np.cbrt(m/obs[0,0])])
    print(r,N,m,p@np.cbrt(v)/(P[0]@np.cbrt(v)),cuts,flush=True)
if __name__=='__main__':
    with open('moments.csv','x',newline='') as file:
        w=csv.writer(file);w.writerow('cap r t mean sd edge q10 q50 q90 larger smaller mean_length length_from_mean'.split())
        for r in [.99,.85,1.]:
            for N in [320,448]:check(w,r,N)
            file.flush()
