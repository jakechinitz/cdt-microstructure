from layers import *
def load(file):
    with open(here/file) as f:return [dict((k,float(v) if k!='case' else v) for k,v in r.items()) for r in csv.DictReader(f)]
z=[r for r in load('A/history.csv') if r['n']==8192 and r['case']!='strong']
z+=load('stress20480.csv')
for file in ('unequal','clock','dip'):
    z+=[r for r in load(file+'.csv') if r['n']==8192]
table=[]
for name in ('rate','curved','mixed','noisy','pulse','strong','unequal','novac','reverse','clock','dip'):
    rows=[r for r in z if r['case']==name and not r.get('local',0)]
    a,b=rows[0],rows[-1]
    res=max(max(i[j] for j in ('Hamiltonian','momentum','gradient')) for i in rows)
    m=dict(case=name,N=b['n'],time=b['t'],Hmin0=a['Hmin'],Hmax0=a['Hmax'],Hmin=b['Hmin'],Hmax=b['Hmax'],Rrms0=a['Rrms'],Rrms=b['Rrms'],Rmax=b['Rmax'],volume0=a['volratio'],volume=b['volratio'],peakConstraint=res,minResolution=min(i['horizonCells'] for i in rows))
    table.append(m)
    print(name,*['%.6g'%x for x in list(m.values())[3:]])
    if name in ('novac','reverse','clock','dip'):continue
    assert b['Hmaxerr']<.01 and b['Rrms']<.05 and b['Rmax']<.10 and m['minResolution']>10 and res<min(b['Hmaxerr'],b['Rrms'])
write(here/'outcomes.csv',table)
for r in z:
    if r.get('local',0) and r['t']==3:print('local',r['case'],r['Hstd'],r['volratio'],r['gradient'])
print('at 0.6 from center using nearest grid x at 4096')
idx=1657
for t in (0.,.5,1.,3.):
    y=np.load(here/'A'/'pulse4096.npz')[str(t)]
    z0=seed('pulse',4096,3.)
    h=(z0[3]+2*z0[4])/3
    exact=z0[5][idx]/(np.cosh(3*t)+h[idx]*np.sinh(3*t))
    print(t,y[5,idx],exact)
