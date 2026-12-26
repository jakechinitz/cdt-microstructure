"""Projected-height control. Recover slices from the original generators without any cell counts."""
from itertools import combinations,islice
import numpy as np,csv
from math import pi
def audit(m,seed,ref):
    d=np.random.default_rng(453019+seed).normal(size=(m,5))
    d*=np.sign(d[:,:1]);d/=np.linalg.norm(d,axis=1)[:,None]
    weights=d[:,0];span=weights.sum()
    it=combinations(range(m),4)
    grid,quad=np.polynomial.legendre.leggauss(96)
    pts=np.r_[[0,1/np.sqrt(2),-1/np.sqrt(2)],grid]*span/2
    vol=np.zeros(len(pts));area=vol.copy()
    bits=np.array([[int(k>>i&1) for i in range(4)] for k in range(16)])
    signs=(-1.)**bits.sum(1)
    V=0.
    while True:
        a=np.asarray(list(islice(it,8192)))
        if not len(a):break
        x=d[a]
        n=np.column_stack([(-1)**i*np.linalg.det(np.delete(x,i,axis=2)) for i in range(5)])
        v=np.linalg.norm(n,axis=1);n/=v[:,None]
        s=n@d.T;s[np.arange(len(a))[:,None],a]=1
        z=(s<0)@weights-span*.5
        w=x[:,:,0];width=w.sum(1)
        shifts=w@bits.T
        jac=v*np.sqrt(1-n[:,0]**2)
        denom=w.prod(1)*6
        V+=2*sum(v)
        for i,p in enumerate(pts):
            for h in (p-z,-p-z):
                take=np.flatnonzero((h>0)&(h<width))
                if not len(take):continue
                r=np.minimum(h[take],width[take]-h[take])
                pdf=(np.maximum(0,r[:,None]-shifts[take])**3@signs)/denom[take]
                assert pdf.min()>-1.e-6
                vol[i]+=v[take]@pdf
                area[i]+=jac[take]@pdf
    R=ref['R']
    assert abs(V/ref['V']-1)<1e-9 and np.allclose(area[1],area[2])
    normal=vol[3:]/area[3:]
    integral=quad@normal*span/2
    approx_V=quad@vol[3:]*span/2
    return [m,seed,span/(2*R),(area[0]/area[1])**(1/3),(area[0]/(2*pi**2))**(1/3)/R,integral/(pi*R),approx_V/V]
if __name__=='__main__':
    with open('temporal_metric.csv') as f:
        refs={(int(a['m']),int(a['seed'])):{k:float(a[k]) for k in ['V','R']} for a in csv.DictReader(f) if a['metric']=='generator'}
    with open('clock_control.csv','x',newline='') as f:
        out=csv.writer(f);out.writerow('m seed span_over_diameter linear_growth equator_R_over_R integrated_normal_over_piR quadrature_volume_over_exact'.split())
        for (m,seed),ref in refs.items():
            row=audit(m,seed,ref);out.writerow(row);f.flush();print(row,flush=True)
