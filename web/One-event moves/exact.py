# weight off: every spot x of the base web has its own four numbers h, and holds (1+h0)(1+h1)(1+h2)(1+h3) events.
# fixed total number of events = the same "price per event" z at every spot. So all spots are independent.
import itertools,math,numpy as np
from scipy.optimize import brentq
M=60;sz=[(a+1)*(b+1)*(c+1)*(d+1) for a,b,c,d in itertools.product(range(14),repeat=4)]
S=np.bincount([s for s in sz if s<=1500],minlength=1501).astype(float);k=np.arange(1501)
def mom(z): p=S*np.exp(-z*k);Z=p.sum();m=(p*k).sum()/Z;return m,(p*k*k).sum()/Z-m*m,Z
print('events per spot | spread per spot | space size per tick: expected ripple for 3x3x3 and 10x10x10 spots')
for m in (2,4,16):
    z=brentq(lambda z:mom(z)[0]-m,1e-3,20);a,v,Z=mom(z);print('%5.1f %8.2f   %.3f   %.3f'%(a,v**.5,v**.5/a/27**.5,v**.5/a/1000**.5))
# direct check that a slab cannot keep a different size: chance (ln) of one tenth of the history being 20% larger, 10x10x10 spots, 10 ticks
z=brentq(lambda z:mom(z)[0]-4,1e-3,20);z2=brentq(lambda z:mom(z)[0]-4.8,1e-3,20);n=10**4
print('ln chance of a stretch 20%% larger, 10^4 spots: %.0f'%(n*((z2-z)*4.8+math.log(mom(z2)[2])-math.log(mom(z)[2]))*1))
