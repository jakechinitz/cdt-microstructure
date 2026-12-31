from late import *
def check():
    rows=[]
    for i in (0,1):
        for tag,j,k in [('initial',0,0),('ordinary',0,5),('mix100',1,1),('mixed',1,5),('late0',0,-1),('late1',1,-1),('late8',8,-1)]:
            guard.gate()
            if k>=0:d=get(i,j,k)
            else:
                with np.load(here0/f'late_{i}_{j}'/'end.npz') as z:d=tuple(z[f] for f in ('h','v','p'))
            r=collect(d)
            print(i,tag,r['edges'],r['direct'],r['eligible'],flush=True)
            rows.append(dict(i=i,name=tag,**r))
    put(here0/'availability.json',rows)
if __name__=='__main__':
    job=guard.limit()
    check()
