"""Summarize the paired histories. Display both seeds individually."""
from pilot import out
import json,statistics as st
def stats(seed,b):
    file=out/f'seed{seed}_b{b}.growth.json'
    d=json.loads(file.read_bytes())
    x,y=[r['summary'] for r in (d[0],d[-1])]
    return dict(weights=b,start=x['six'],end=y['six'],prep0=x['six_prep_A'],prep1=y['six_prep_A'],other0=x['six_other_A'],other1=y['six_other_A'],
    avg5=y['ball5'],init5=x['ball5'],error0=x['origin_error'],error1=y['origin_error'])
def rows():
    for seed in (24121,24122):
        r=[stats(seed,b) for b in (2,3,4,5)]
        for q in r:
            assert abs(q['end']-(q['prep1']+q['other1'])/2)<1.e-10
            print('| %d | %d | %.1f to %.1f | %.1f to %.1f | %.1f to %.1f | %.2f to %.2f | %.2f to %.2f |'%(seed,q['weights'],*[q[k]*100 for k in ('start','end','prep0','prep1','other0','other1')],q['init5'],q['avg5'],q['error0']*100,q['error1']*100))
if __name__=='__main__':rows()
