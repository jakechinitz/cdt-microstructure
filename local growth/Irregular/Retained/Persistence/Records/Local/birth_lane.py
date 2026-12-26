"""Exact integer path sums. Two persistent amplitudes per size, no archived path."""
from fractions import Fraction as F
from itertools import product
from scores import base
from datetime import datetime
import json
def step(x):
    y=[[0,0] for _ in range(len(x)+1)]
    for n,(a,b) in enumerate(x):
        y[n][0]+=a+b;y[n+1][1]+=a-b
    return y
def trial():
    x=[[1,0]];rows=[]
    for t in range(1,65):
        before=x;x=step(x)
        assert sum(a*a+b*b for a,b in x)==2**t
        assert x[0][1]==x[-1][0]==0
        # adjoint on the image, with the normalization factors combined
        z=[[F(a+d,2),F(a-d,2)] for (a,b),(c,d) in zip(x,x[1:])]
        assert z==before
        if t<=10:
            target=[[0,0] for _ in x]
            for seq in product((0,1),repeat=t):
                sign=(-1)**sum(j*k for j,k in zip(seq,seq[1:]))
                target[sum(seq)][seq[-1]]+=sign
            assert target==x
        if t in (3,8,64):
            rows.append(dict(t=t,probability=[str(F(a*a+b*b,2**t)) for a,b in x]))
    assert rows[0]['probability']==['1/8','5/8','1/8','1/8']
    return rows
if __name__=='__main__':
    rows=trial();print(rows[0])
    o=base/datetime.now().strftime('lane_%Y%m%d_%H%M%S_%f')
    o.mkdir();print(o.name);(o/'paths.json').write_text(json.dumps(rows,indent=2))
