from pathlib import Path
import csv,math
here=Path(__file__).resolve().parent
def read(f):
    with (here/f).open() as a:
        return list(csv.DictReader(a))
def brief(group,rows):
    first=rows[0];last=rows[-1]
    return dict(group=group,case=last.get('case','-'),method=last['method'],n=last['n'],t=last['t'],
        peakOldRMS=max(float(x.get('oldRMS','0')) for x in rows) if 'oldRMS' in last else '',
        finalOldRMS=last.get('oldRMS',''),finalVolumeAdvantage=last.get('extra',''),finalHerror=last['Hmaxerr'],
        finalRMS=last['Rrms'],finalRmax=last['Rmax'],finalEnergyError=last['Hamiltonian'],
        worstGradient=max(float(x['gradient']) for x in rows),
        worstEnergy=max(float(x['Hamiltonian']) for x in rows),
        worstMomentum=max(float(x['momentum']) for x in rows),resolution=min(float(x['horizonCells']) for x in rows))
rows=[]
for n in (448,896,1792,3584):
    for method in ('metric','angles'):
        for group in ('matched','seam'):
            r=brief(group,[x for x in read(group+str(n)+'.csv') if x['method']==method])
            rows.append(r)
            if group=='matched' and n==3584:
                assert r['resolution']>10 and float(r['finalHerror'])<.01 and float(r['finalRMS'])<.05 and float(r['finalRmax'])<.10
for n in (224,448,896,1792,3584,7168):
    group=read('bands'+str(n)+'.csv')
    for mode,method,double in sorted({(x['case'],x['method'],x['double']) for x in group if x['case'] in ('resolved','sharp')}):
        cases=[x for x in group if x['case']==mode and x['method']==method and x['double']==double and float(x['cfl'])!=.21]
        rows.append(brief('double' if double=='1' else 'single',cases))
for n in (896,3584):
    a=read(f'volume_check{n}.csv')
    b=[x for x in read(f'bands{n}.csv') if x['case']=='noadd']
    assert len(a)==len(b) and max(abs(float(x['physVolume'])/float(y['physVolume'])-1) for x,y in zip(a,b))<1.e-7
with (here/'comparison.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for r in rows:
    if r['n']=='3584' and r['group'] in ('matched','seam'): print(r)
