"""Independent input check. No access to project run data.
Python 3 with requests, pymupdf, numpy, scipy. Run from the project directory or the script folder.
"""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.optimize import minimize_scalar
import pymupdf as pdf, requests
url='https://arxiv.org/pdf/0807.4481'
data=requests.get(url,timeout=45).content
digest=hashlib.sha256(data).hexdigest()
assert digest=='9d23d42f9cf9d7407898d39ec0a2a21ac95eeb68f027a04efb67f013bb54f049'
doc=pdf.open(stream=data,filetype='pdf')
# Inputs from J.12. Euclidean coordinates: one spatial channel, five mixed.
# These are the couplings of the requested action, not fitted outputs.
kappa=3.4215623928143537
delta=.5849849021308499
C=(16*math.log(2)/math.sqrt(3))/(186624*math.pi)**(1/3)
# Figure 2. Recover the plotted shape, not a new fit of the original MC data.
# 80 positions, symmetric half-integer abscissae, point centers read from vector paths.
fig=doc[12].get_drawings()
x0,y0,x1,y1=fig[1]['rect']
t=np.arange(-39.5,40)
widths={}
for j,kap in [(2,3.6),(3,2.2)]:
    items=fig[j]['items'][1:]  # remove legend
    assert all(it[0]=='l' for it in items)
    assert all(abs(a[2].x-b[1].x)<.001 for a,b in zip(items,items[1:]))
    pts=np.array([tuple(items[0][1])]+[tuple(it[2]) for it in items])
    x=(pts[:,0]-x0)/(x1-x0)*80-40
    assert max(abs(x-(np.round(x-.5)+.5)))<.03 and np.all(np.diff(x)>0)
    v=np.interp(t,x,10000*(y1-pts[:,1])/(y1-y0))
    assert abs(v.sum()/160000-1)<.001
    # The plot sums to N41, twice the Eq.13 tetrahedral count. Width is independent of amplitude units.
    def shape(w):
        return np.cos(np.clip(t/w,-np.pi/2,np.pi/2))**3
    def fit(v):
        def residual(w):
            g=shape(w)
            return np.linalg.norm(v-(v@g)/(g@g)*g)**2
        w=minimize_scalar(residual,bounds=(2,25),method='bounded').x
        return dict(w=w,s=w/160000**.25,rms_fraction=math.sqrt(residual(w)/80)/max(v))
    widths[kap]=dict(fit=fit(v),floor_removed=fit(v-v.min()),sum=float(v.sum()))
# Figure 12, top panel. Axes x = [0,4], y = [0.01,0.06]. Use filled circular data markers.
fig=doc[30].get_drawings()
x0,y0,x1,y1=fig[1]['rect']
stiff={}
for mark in fig:
    if mark['type']!='f' or mark['fill']!=(0.,0.,0.):continue
    x,y,u,v=mark['rect']
    if y>y1 or not 2.8<u-x<3.0:continue
    kap=round(4*((x+u)/2-x0)/(x1-x0),1)
    stiff[kap]=.01+.05*(y1-(v+y)/2)/(y1-y0)
assert sorted(stiff)==[.3,1.2,1.7,2.2,2.7,3.6]
def interp(q):
    lo=max(x for x in q if x<=kappa)
    hi=min(x for x in q if x>=kappa)
    return q[lo]+(q[hi]-q[lo])*(kappa-lo)/(hi-lo)
s=interp({k:f['fit']['s'] for k,f in widths.items()})
s_floor=interp({k:f['floor_removed']['s'] for k,f in widths.items()})
k=interp(stiff)
# J.11 uses k1 in the Eq.19 tetrahedral-volume convention of this paper.
def ratio(s,k):return C*s**(4/3)/k
# Table 1 method (a), arXiv:1603.02076. Eq.9 fixes only Gamma*s0^2.
# Interpolate the table measurements first. Width alone comes from the other study.
a=interp({2.2:1.82,3.6:1.34})
prod=3*math.sqrt(6)/(math.sqrt(math.sqrt(5)/96)*a*a)
table=dict(a=a,Gamma_times_s2=prod,hybrid_k=s*s/prod,hybrid_R=ratio(s,s*s/prod))
res=dict(digest=digest,source=url,kappa0=kappa,requested_Delta=delta,external_Delta=.6,fig2=widths,fig12=stiff,s=s,k1=k,R=ratio(s,k),R_floor_removed=ratio(s_floor,k),later_paper_table1=table)
print(json.dumps(res,indent=2))
with Path(__file__).with_name('external.json').open('x') as f:json.dump(res,f,indent=2)
