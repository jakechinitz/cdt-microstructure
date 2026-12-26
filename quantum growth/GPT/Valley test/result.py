from compare import *
import math
def contrasts():
    with open('sums.csv') as f:
        tab={r['name']:r for r in csv.DictReader(f)}
    for lab,left,right in [('adjacent','samev0','samep0'),('continued','samev1','samep1'),('stacked_end','2110','2200'),('stacked_join','2111','2201')]:
        for name,v in tab.items():
            if not name.startswith(left+'_'):continue
            alt=right+name[len(left):]
            p=tab[alt]
            r=cmp(name,alt)
            assert r['wall_diff']==r['length_diff']==r['tick_diff']==0
            ratios=[math.exp(float(v['log'+str(i)])-float(p['log'+str(i)])) for i in range(8)]
            k=.0459
            ratio=ratios[1]
            out=dict(test=lab,**r,valley_count=v['count'],peak_count=p['count'],seed_ratio=math.exp(k*r['dC']),euclidean_ratio=ratio,second_k=ratios[2],
                     euclidean_per_filling=ratio/ratios[0],trial_phase_ratio=ratios[3],trial_per_filling=ratios[3]/ratios[0],
                     at_price_01=ratios[5],at_price_012=ratios[6],
                     extra_log_for_tie=-math.log(ratio),extra_log_for_10pct=math.log(1.1/.9/ratio))
            yield out
if __name__=='__main__':
    with open('contrasts.csv','x',newline='') as f:
        for i,r in enumerate(contrasts()):
            if i==0:
                wr=csv.DictWriter(f,fieldnames=list(r));wr.writeheader()
            wr.writerow(r);f.flush()
            print(r['valley'],r['valley_count'],r['peak_count'],r['seed_ratio'],r['euclidean_ratio'],r['euclidean_per_filling'],r['trial_per_filling'],flush=True)
