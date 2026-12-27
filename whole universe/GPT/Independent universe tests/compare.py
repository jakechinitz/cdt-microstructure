"""Compare a restricted production test at lambda=0 with the reference catalogue.
JSON lines: {"simplices":[...], "timelike":[...], "visits":1}.
Can aggregate identical states. Include holding times, including rejected attempts.
"""
import sys,json,csv
from catalogue import key
import numpy as np
def class_key(row):
    S,T=({tuple(sorted(e)) for e in row[a]} for a in ('simplices','timelike'))
    return key(S,T)[0]
def compare(records):
    ref=json.load(open('fixture.json'))['states']
    ids={class_key(row):row['id'] for row in ref}
    p=np.array([float(r['exact']) for r in csv.DictReader(open('target.csv'))])
    cnt=np.zeros_like(p)
    for state in records:
        k=class_key(state)
        if k not in ids:raise ValueError('Outside the restricted 258-state test domain')
        n=state.get('visits',1)
        if type(n)!=int or n<1:raise ValueError('visits must be a positive integer')
        cnt[ids[k]]+=n
    if cnt.sum()==0:raise ValueError('No samples')
    q=cnt/cnt.sum()
    return dict(visits=int(cnt.sum()),visited=int((cnt>0).sum()),TV=float(abs(q-p).sum()/2),
                P80=float(q[0]),P82=float(sum(q[1:9])),P84_split=float(q[9]),P84_pair=float(sum(q[10:])))
if __name__=='__main__':
    with open(sys.argv[1]) as f: print(json.dumps(compare(json.loads(l) for l in f if l.strip()),indent=2))
