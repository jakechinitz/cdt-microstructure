import enumerate_webs as e
import volume as v
import csv
e.sites=v.sites=[(i,0,0) for i in range(4)]
with open('strip.csv','x',newline='') as f:
    w=None
    for m in range(1,16,2):
        r=e.calc((m,3.3))
        if w is None:
            w=csv.DictWriter(f,fieldnames=list(r))
            w.writeheader()
        w.writerow(r)
        f.flush()
        print(m,r['bad'],r['miss'],r['cost'],flush=True)
