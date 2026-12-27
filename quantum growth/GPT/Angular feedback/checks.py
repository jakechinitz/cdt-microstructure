import numpy as np,csv,json
from angles import S,c,alpha
from pathlib import Path
def read(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def sel(a,**kw):return [x for x in a if all(x[k]==str(v) for k,v in kw.items())]
def mx(a,k):return max(abs(float(x[k])) for x in a)
a=read('binary');u=read('evolution');p=read('populated');m=read('multi');e=read('ensemble')
assert len(a)==162 and len(u)==66
assert max(mx(a,'energyerr'),mx(u,'energyerr'),mx(a,'normerr'),mx(u,'normerr'))<1e-7
print('price',-alpha*(2*np.pi+3*c),'flip',-alpha*c)
print('max projected residual angle',mx(p,'mean_abs_shape'))
for k in [3,5]:
    f=sel(m,B=2,width_count=k)
    print(k,mx(f,'meanerr'),mx(f,'sderr'),min(float(x['fidelity']) for x in f if x['t'] in ['2.0'] or (x['t']=='1.5' and x['r']=='0.85')))
for seed in ['empty','broad']:
    for mode in ['full','matched']:
        y=sel(a,r=.99,initial=seed,law=mode,t=2.0)[0]
        print(seed,mode,y['n'],y['excess'])
for cap in [9,10]:
    y=sel(u,cap=cap,law='full',t=1.0)[0]
    print(cap,y['meanN'],y['p'+str(cap)],y['neck'],y['distance'])
for power in [0,1]:
    x,y=[sel(e,N=k,power=power)[0] for k in [9,10]]
    assert max(float(b['load']) for b in (x,y))<1.25 and float(y['load'])-float(x['load'])<.02
    assert abs(float(y['scaled'])/float(x['scaled'])-1)<.1 and min(float(b['healthy']) for b in (x,y))>.5
# Apply the same static formula to the two prior periodic 27-region fillings.
with open('prior_geometry.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('sample K seed r time mode V T static_action angular_H'.split())
    for row in read('../Integrated geometry/run1/checked/geometry'):
        V,T=int(row['vertices']),int(row['tetra'])
        w.writerow([row[k] for k in ['test','K','seed','r','time','mode']]+[V,T,S(V,T),-alpha*S(V,T)])
