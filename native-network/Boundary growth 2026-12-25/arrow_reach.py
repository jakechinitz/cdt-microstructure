"""Check forward reachability on meridians and expansion of their graph separation."""
import numpy as np,csv
from math import pi,acos,sin,cos
rng=np.random.default_rng(101253)
alpha=pi/4
with open('arrow_reach.csv','x',newline='') as f:
    w=csv.writer(f)
    w.writerow('angle_deg m reach predicted d_first d_last mean_reverse_flips'.split())
    for deg in (0,10,30,60):
        angle=deg*pi/180
        sep=acos(np.clip(sin(alpha)*cos(angle),-1,1))
        p=max(0,(sep-pi/4)/(2*pi))
        for m in (20,48,128,512,2048):
            stats=[]
            for _ in range(40):
                a,b,c=rng.normal(size=(3,100,m))
                u=b*cos(angle)+c*sin(angle)
                x=(a+b)*a<0; y=u*a<0
                rev=(x&~y).sum(1)
                stats.extend(zip(rev==0, (x!=((a+u)*a<0)).mean(1),(y!=(b*a<0)).mean(1),rev))
            r,d0,d1,n=np.mean(stats,0)
            pred=(1-p)**m
            assert abs(r-pred)<5*np.sqrt(pred*(1-pred)/4000)+.001
            w.writerow([deg,m,r,pred,d0,d1,n])
