import sys
tot=0
for f,c in (('g2x2x2',1),('g2x2x3',1),('g2x3x3',0),('g3x3x3',0),('g4x4x4',0)):
    R=[l.split() for l in open('/tmp/exact/'+f)];h=[int(r[3]) for r in R];ids={int(r[0]) for r in R};miss={int(x.split(':')[0]) for r in R for x in r[5:]}-ids;tot+=len(R)
    print(f,'webs',len(R),'complete' if not miss else 'cut off (%d missing)'%len(miss),'| smallest value of the busiest point: %d corners (flat 4)'%(min(h)*2/5),'| webs with bend exactly 0: %d'%sum(int(r[1])==0 for r in R))
print('all webs',tot)
b=.26893;print('per new point (+1): contents or ripples needed %.4f Planck masses, 14 points %.3f; per seam point (-1): theta = %.2f'%(b/2,7*b,(39.6*b/2)**.5))
rho=.31*8.6e-27;v=1.9023*(1.616e-35)**3;print('matter per cell today, Planck masses: %.1e, short by %.0e'%(rho*v/2.176e-8,b/2/(rho*v/2.176e-8)));print('least joining strength at a negative point: %.4f'%(b/4))
# regular shape holds the most volume for given equal faces
import numpy as np
rng=np.random.default_rng(0);m=0
for _ in range(20000):
    a,b_,c=np.exp(rng.normal(size=3)*.5);A=.5*np.sqrt(a*a*b_*b_+b_*b_*c*c+a*a*c*c);m=max(m,(a*b_*c/3)/A**1.5)
print('volume/face^1.5: best of 20000 random equal-face cells %.4f, regular %.4f'%(m,(1/3)/(.5*3**.5)**1.5))
