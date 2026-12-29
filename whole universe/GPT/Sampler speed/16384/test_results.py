"""Rebuild paired CPU tables from verified outputs. A minimum of two opposite-order rounds."""
import json
from experiment import lab,compare,input_state,here,sha,check,decode
def stats(k,n=20):
 totals={}
 for s in ('hump','even'):
  for j in [0,1]:
   d=lab/f'{s}{k}_{n}_{j}'
   src=input_state(k,s)
   start=decode(src.read_bytes(),k)[0]
   row=totals.setdefault(s,{})
   for version in ['fast','wide','memo','both']:
    p=d/version
    rec=json.loads((p/'time.json').read_text())
    assert rec['exe']==sha(here/(version+str(k))/'native.exe')
    assert rec['source']==sha(src) and rec['out']==sha(p/'next.state')
    check(p,k,start,start+n,16384)
    compare(d/'fast',p)
    row[version]=row.get(version,0)+rec['cpu']
 pooled={v:sum(t[v] for t in totals.values()) for v in totals['even']}
 print(k,'raw seconds',totals,'total',pooled,flush=True)
 print('savings', {v:round(100*(1-pooled[v]/pooled['fast']),2) for v in pooled},flush=True)
 passed=[v for v in pooled if pooled[v]<=.9*pooled['fast'] and all(t[v]<=t['fast'] for t in totals.values())]
 print('passed timing screen',passed,flush=True)
 return totals,passed
if __name__=='__main__':
 import sys
 for k in sys.argv[1:]:stats(int(k))
