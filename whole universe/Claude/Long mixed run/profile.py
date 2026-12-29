# average volume per layer, each snapshot turned so its fattest side is centred. usage: profile.py dir names...
import sys,glob,numpy as np
d=sys.argv[1];h=np.exp(2j*np.pi*np.arange(10)/10);allp=[]
for n in sys.argv[2:]:
    r=[]
    for f in sorted(glob.glob(f'{d}/{n}_0*.vol')):r+=[list(map(float,l.split(','))) for l in open(f) if l.strip()]
    r=np.array(r);r=r[len(r)//5:];V=r[:,5:15];z=(V*h).sum(1);c=np.round(np.angle(z)/(2*np.pi/10)).astype(int)
    W=np.array([np.roll(v,5-k) for v,k in zip(V,c)]);A=r[:,3];allp.append(W.mean(0))
    print('%-9s'%n,'layers, centred:',' '.join('%5.0f'%x for x in W.mean(0)),'| hump size spread 5/25/50/75/95%:',' '.join('%.2f'%q for q in np.quantile(A,[.05,.25,.5,.75,.95])),'| fattest layer %.0f thinnest %.0f'%(V.max(1).mean(),V.min(1).mean()))
a=np.array(allp);print('mean     ',' '*16,' '.join('%5.0f'%x for x in a.mean(0)));print('largest gap between chains, share of the layer: ',' '.join('%.2f'%x for x in (a.max(0)-a.min(0))/a.mean(0)))
