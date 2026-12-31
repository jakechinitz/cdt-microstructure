from observer_scores import *
def read(s):
    with open('obs_'+s+'.csv',newline='') as f:
        return list(csv.DictReader(f))
def avg(rows,k,convert=False):
    a=np.mean([float(r[k]) for r in rows]);return np.exp(a) if convert else a
q=[v for v in read('frames') if v['samples']=='384']
tail=[v for v in read('strict') if v['samples']=='384']
for h in webs:
    w=[v for v in tail if v['web']==h]
    print(h,'strict',np.round([avg(w,k) for k in ('median','stuck','reached1','reached10')],4),'max frac',max(float(x['reached1']) for x in w),'pairs',sum(int(x['pairs']) for x in w),sum(int(x['adjacent']) for x in w),'slabs',sum(int(x['near_pairs']) for x in w),sum(int(x['slabs']) for x in w))
print('all strict',*[avg(tail,k) for k in ['median','stuck','reached1','reached10']])
print('step, 1%, 10%. columns are radius, spread, high, fixed, near, matched')
for mode in modes:
    for h in webs:
        R=[]
        for sc in scales:
            w=[v for v in q if (v['mode'],v['scale'],v['web'])==(mode,sc,h)]
            a=[avg(w,k,k in ['high','parity','near','matched']) for k in ('radius','spread','high','parity','near','matched')]
            R.append(' '.join(f'{x:.3f}' for x in a))
        print(mode,h,' | '.join([R[2],R[0],R[1]]))
for m in modes:
    for n in ('384','96'):
        print(m,n,'H3 then H4')
        for w in ('H3','H4'):
            z=[float(x['spread_vs_calm']) for x in read('groups') if x['web']==w and x['samples']==n and x['mode']==m and x['scale']!='step']
            print(w,np.round(z,4))
for v in read('decisions'):
    if v['samples']=='384':print(*v.values())
