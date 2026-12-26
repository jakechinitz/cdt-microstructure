import csv,numpy as np
from scipy.optimize import brentq
from pathlib import Path
for stem in ['front_ok','front_scaled']:
    rows=list(csv.DictReader(open(stem+'_stats.csv')))
    for b in sorted({float(r['b']) for r in rows},reverse=True):
        z=[r for r in rows if float(r['b'])==b]
        rho,C,q,h=[np.mean([float(r[key]) for r in z]) for key in ['E_over_K','C','response','h_links']]
        def mult(h):
            u=np.exp(-3*h)
            return (1-u)/(b*rho*(3*u+u**3+3*u*u/(1-u)**2))
        print(stem,b,'C',round(C,4),'need',round(mult(h),4),'seen',round(q,4),'pred',round(brentq(lambda x:mult(x)-q,.00001,.2)/np.cbrt(b/2),4))
