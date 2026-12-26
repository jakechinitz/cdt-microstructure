"""Cross-check fixed-b front conversion on independently generated histories."""
from pathlib import Path
from collections import defaultdict
import numpy as np,csv
here=Path(__file__).resolve().parent
rows=[]
for stem in ['front_ok','front_scaled']:
    runs=defaultdict(list)
    for r in csv.DictReader(open(here/(stem+'.csv'))):
        if float(r['b'])>0:runs[(float(r['b']),int(r['seed']))].append(r)
    for (b,s),v in runs.items():
        a={k:np.array([float(x[k]) for x in v]) for k in v[0]}
        t=a['t'];B=a['births'];E=a['events'];K=a['links']/4
        assert np.array_equal(np.diff(K)*4,a['missing'][1:])
        m=3*(t-1);m[:4]=[0,3,3,7];P=np.convolve(B,m.cumsum())[:len(t)]
        base=K[0];mask=(K<.15*(a['L'][0]+B.cumsum())**3)&(P>base)
        ok=mask&(a['stubs']==0)
        if ok.sum()<3:
            print('excluded',stem,b,s,ok.sum());continue
        def late(z):return np.median(z[ok][-8:])
        k=late((K-base)/np.maximum(P,1))
        rho=(E/K)[ok].mean()
        err=late(((base+.65604*P)/K)**(1/3)-1)
        rows.append((stem,b,s,k,rho,late(a['degree4']/a['endpoints']),err,late(((base+P)/K)**(1/3)-1)))
with open(here/'independent_front.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('stem b seed kappa EperK degree4 widthcal widthadd'.split());w.writerows(rows)
for key in sorted({r[1] for r in rows})+[None]:
    r=np.array([z[3:] for z in rows if key is None or z[1]==key])
    print(key,len(r),'mean k rho degree4 err_cal err_add',np.round(r.mean(0),5),'min/max k',np.round([min(r[:,0]),max(r[:,0])],4),'max err',abs(r[:,-2]).max().round(4))
