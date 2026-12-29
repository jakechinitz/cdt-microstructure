from pathlib import Path
import json,csv
from verify import read,facets
with open('witness.csv','x',newline='') as out:
    w=csv.writer(out);w.writerow(['path','flip','four_witnesses','inverse','has_witness'])
    for line in open('candidates.jsonl'):
        path,(core,cs,inv)=json.loads(line)
        K,T,L=read(path,True);stars=facets(K,1)
        def d(x,y):return L[min(x,y),max(x,y)]*(1 if x<y else -1)
        a=sum(all(d(x,m)*d(m,y)==1 for m in wall) for x,y,wall in cs)
        b=sum(any(d(x,v)*d(v,y)==1 for v in set().union(*stars[m,])-{x,y,m}) for x,y,m in inv)
        assert a==len(cs) and b==len(inv) and not core
        w.writerow([path,len(cs),a,len(inv),b])
