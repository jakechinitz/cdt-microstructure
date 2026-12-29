from analyze import *
sys.path.insert(0,'../Concentration')
from diagnose import scan,C
def observe(stem):
    x=np.genfromtxt(stem+'.csv',delimiter=',',names=True)
    first=np.flatnonzero(x['noninteger']>=.5)
    tag=stem+'_'+str(int(x[-1]['sweep']))
    K,ct,P,L,H=scan(Path(tag+'.txt'))
    return dict(stem=stem,N4=len(K),N0=len(ct),peak=max(ct.values()),mismatch=x['noninteger'][-1],first50=(x['sweep'][first[0]] if len(first) else None),all_spatial_min_cuts=sum(not any(L[e] for e in C(f,2)) for f in H))
def buf():
    rows=[];checks=[]
    for a,b in [('wide','u2048'),('follow','carry')]:
        for s in ['thin','spread']:
            root=a+'_'+s
            x=np.genfromtxt(root+'.csv',delimiter=',',names=True)
            y,_=load(b+'_'+s)
            assert len(x)==len(y)
            diff=np.flatnonzero(x!=y)
            chk=verify(root+'_'+str(int(x[-1]['sweep'])))
            checks.append(chk)
            _,ub,ab,ut,at=Path(root+'.times').read_text().splitlines()[-1].split(',')
            u=x[len(x)//2+1:]
            row=dict(stem=root,first_diff=(x['sweep'][diff[0]] if len(diff) else None),excess_B=int(ub),accepted_B=int(ab),big_tent_attempts=int(ut),accepted_big_patch=int(at),max_peak=max(x['peak']),**{k:u[k].mean() for k in keys})
            print(row,flush=True)
            rows.append(row)
    save('buffer.csv',rows);save('buffer_checks.csv',checks)
if __name__=='__main__':
    if sys.argv[1]=='wide':buf()
    else:
        rows=[observe(stem) for stem in [s for t in (512,1024,2048) for s in stems(t)]+['carry_thin','carry_spread']+[f'length{l}_{s}' for l in range(3) for s in ('thin','spread')]]
        save('ends.csv',rows)
