"""Coarea test of closed bit histories. No fit or rescaling of the area."""
from itertools import combinations,islice
import numpy as np,csv
from math import pi,comb
from bridge import counts
def audit(m,seed,profiles):
    d=np.random.default_rng(453019+seed).normal(size=(m,5))
    d*=np.sign(d[:,:1]);d/=np.linalg.norm(d,axis=1)[:,None]
    hist=np.zeros((m-3,3))
    it=combinations(range(m),4)
    while True:
        a=np.asarray(list(islice(it,8192)))
        if not len(a):break
        x=d[a]
        n=np.column_stack([(-1)**i*np.linalg.det(np.delete(x,i,axis=2)) for i in range(5)])
        v=np.linalg.norm(n,axis=1)
        signs=(n/v[:,None])@d.T
        signs[np.arange(len(a))[:,None],a]=1
        assert abs(signs).min()>1e-12
        h=(signs<0).sum(1)
        # The cross-section Jacobian is the 3-parallelepiped spanned by u1-u4,...,u3-u4
        diff=x[:,:3]-x[:,3:]
        jac=np.sqrt(np.linalg.det(diff@diff.transpose(0,2,1)))
        g=x@x.transpose(0,2,1)
        assert np.allclose(jac,v*np.sqrt(np.linalg.inv(g).sum((1,2))),rtol=2e-6)
        for j,w in enumerate([None,v,jac]):
            s=np.bincount(h,weights=w,minlength=m-3)
            hist[:,j]+=s+s[::-1]
    assert hist[:,0].sum()==2*comb(m,4)
    flags=np.convolve(hist[:,0],[24,72,72,24])
    if m==20:assert (flags==counts(m,seed)[0]).all()
    for name,vol,area in [('orthogonal',hist[:,0],2*hist[:,0]),('generator',hist[:,1],hist[:,2])]:
        V=vol.sum();R=(3*V/(8*pi*pi))**0.25
        # exact volume of the t..t+1 strip and area at the midpoint
        strips=np.convolve(vol,np.asarray([1,11,11,1])/24.)
        A=np.convolve(area,np.asarray([1,23,23,1])/48.)
        assert np.isclose(sum(A),area.sum()) and np.isclose(sum(strips),V)
        mid=lambda a,t:a[t-1:t+1].mean()
        peak=mid(A,m//2)
        ratio=(peak/mid(A,m//4))**(1/3)
        test=np.sin(pi*(np.arange(m)+.5)/m)**3
        error=np.linalg.norm(A/A.sum()-test/test.sum())/np.linalg.norm(test/test.sum())
        for i in range(m):
            profiles.writerow([m,seed,name,i+.5,flags[i],strips[i],A[i]])
        yield [m,seed,name,V,R,ratio,(peak/(2*pi**2))**(1/3)/R,V/A.sum()/(pi*R/m),error]
if __name__=='__main__':
    with open('temporal_metric.csv','x',newline='') as f,open('temporal_slices.csv','x',newline='') as g:
        w=csv.writer(f);p=csv.writer(g)
        w.writerow('m seed metric V R linear_growth equator_R_over_R mean_normal_step_over_round relative_area_error'.split())
        p.writerow('m seed metric h flags strip_volume mid_area'.split())
        for m in [20,32,48]:
            for seed in range(31,35):
                for row in audit(m,seed,p):w.writerow(row);print(row,flush=True)
