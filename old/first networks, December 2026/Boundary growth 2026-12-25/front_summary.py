from pathlib import Path
import csv, numpy as np
from collections import defaultdict
def audit(stem):
    data=defaultdict(list);age=defaultdict(dict)
    for r in csv.DictReader(open(stem+'.csv')):
        data[r['b'],r['seed']].append({k:int(v) for k,v in r.items() if k!='b'})
    for r in csv.DictReader(open(stem+'_age.csv')):
        age[r['b'],r['seed'],int(r['t'])][int(r['age'])]=[int(r['count']),int(r['holes'])]
    for (bs,ss),v in data.items():
        b=float(bs);T=len(v)-1;L=v[0]['L']
        a={k:np.array([r[k] for r in v]) for k in v[0]}
        if b<0:
            t=a['t']
            assert (a['events']==L**3).all()
            assert (a['delayed_departures']==2*(t+2)*(t+3)).all()
            assert (a['broken']==12*(t+2)).all()
            assert (a['missing'][4:]==12*(t[4:]-1)).all()
            continue
        assert not a['invalid'].sum()
        z=2*T//3
        K=a['links']/4;E=a['events']
        h=np.log(K[T]/K[z])/(3*(T-z));he=np.log(E[T]/E[z])/(3*(T-z))
        C=h/np.cbrt(b/2)
        # exclude any dangling targets, partial second steps only affect the square measurement
        sl=a['t']>z; complete=sl & (a['stubs']==0)
        ds=sl & (a['incomplete']==0)
        def ratio(x,y,mask=sl):
            if not mask.any():return np.nan
            return x[mask].sum()/y[mask].sum()
        avg=ratio(E,K); D=ratio(a['missing'],4*E); lag=ratio(a['delayed_crossings'],4*K,complete)
        good=ratio(a['degree4'],a['endpoints'],complete); broken=ratio(a['broken'],6*E,ds)
        # compare impulse sum over actual cohorts to isolated unwrapped fronts
        M=np.r_[0,12,12,28,12*(np.arange(4,T+1)-1)]
        pred=np.convolve(a['births'],M)[:T+1]
        response=ratio(a['missing'],pred)
        total=np.zeros(7);min_initial=0
        for t in range(z+1,T+1):
            cohort=a['births'][:t+1][::-1]
            F=(1-np.exp(-h*np.arange(t+1)))**2
            total[0]+=cohort.sum();total[1]+=cohort@F
            dist=age[bs,ss,t]
            assert sum(p[0] for p in dist.values())==4*K[t]
            assert sum(p[1] for p in dist.values())==a['missing'][t]
            for j,(count,holes) in dist.items():
                if j<0:total[2]+=count;min_initial+=count*F[-1];continue
                total[3]+=count;total[4]+=count*F[j];total[5]+=holes;total[6]+=holes*F[j]
        n,s,initial,p,q,m,r=total
        yield [L,b,ss,T,h,he,C,avg,D,lag,good,broken,response,initial/(initial+p),s/n,q/p,r/m,complete.sum(),ds.sum(),np.cbrt((q+min_initial)/(initial+p)),np.cbrt((q+initial)/(initial+p)),ratio(a['delayed_crossings'],4*K),ratio(a['broken'],6*E),ratio(a['broken']+a['incomplete'],6*E),ratio(a['stubs'],4*K)]
if __name__=='__main__':
    cols='L b seed T h_links h_events C E_over_K missing delayed degree4 broken response initial_share birth_F link_F hole_F complete_ticks square_ticks lower_proxy upper_proxy lag_all sq_low sq_high stub'.split()
    for stem in ('front_ok','front_scaled'):
        rows=list(audit(stem))
        with open(stem+'_stats.csv','x',newline='') as f:
            w=csv.writer(f);w.writerow(cols);w.writerows(rows)
        a=np.array(rows,float)
        for b in sorted(set(a[:,1]),reverse=True):
            z=a[a[:,1]==b]
            print(len(z),' '.join(f'{k}={np.nanmean(x):.4g}' for k,x in zip(cols,z.T)))
