from pathlib import Path
import json,sys,collections
sys.path.insert(0,str(Path('../Causal sampler audit').resolve()))
from read_sample import read,check,clock_defects,facets
import csv
def verify(f):
    K,T,lab=read(f,True)
    tag,d=check(K,T)
    assert tag=='ok' and len({lab[e]*d[e] for e in T})==1
    a=collections.Counter(i for s in K for i in s)
    assert all(len(q)==2 for q in facets(K,4).values())
    fn=str(f).split('.')[0].replace('_mid','')
    rows=list(csv.DictReader(open(fn+'.csv')))
    row=rows[(len(rows)-1)//2 if '_mid' in f.stem else -1]
    assert (len(K),len(a),max(a.values()))==tuple(int(row[k]) for k in ('N4','N0','peak'))
    return dict(file=f.name,causal=True,N4=len(K),N0=len(a),peak=max(a.values()),clock_triangles=len(clock_defects(K,d)))
if __name__=='__main__':
    b=int(sys.argv[1])
    with open(f'checks_b{b}.csv','x',newline='') as g:
        n=0
        for f in sorted(Path().glob(f'n*_b{b}*.txt')):
            z=verify(f)
            if not n:
                w=csv.DictWriter(g,fieldnames=z);w.writeheader()
            n+=1
            w.writerow(z);g.flush()
        print(n,'causal and measurement checks passed')
