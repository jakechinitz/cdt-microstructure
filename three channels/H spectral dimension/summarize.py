"""Aggregate spectral curves. No geometry reads."""
import os,psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, json, csv
def read(file):
    A=[json.loads(x) for x in Path(file).read_text().splitlines()]
    assert len(A)==16 and [x['name'] for x in A]==['H1','H2','H3','H4']*4
    assert all(x['times']==A[0]['times'] for x in A)
    assert len(set(x['hash'] for x in A))==16
    return A
A=read('curves.jsonl');B=read('additional.jsonl')
assert len({x['hash'] for x in A+B})==32
T=np.array(A[0]['times']);S=np.sqrt(T[1:]*T[:-1])
def dim(p):return -2*np.diff(np.log(p),axis=-1)/np.diff(np.log(T))
def comparison(Y):
    peak=Y.max(-1)
    ctrl=peak[:2].mean()
    dist=peak[2:]-ctrl
    decision='SAME' if (abs(dist)<=.30).all() and (peak[2:]<4.5).all() else ('DIFFERENT' if (dist>.50).any() or (peak[2:]>5).any() else 'UNCLEAR')
    return dict(peaks=peak.tolist(),mean_ctrl=float(ctrl),contrast=dist.tolist(),decision=decision)
def summarize(rows):
    raw=np.asarray([x['P'] for x in rows]).reshape(-1,4,len(T),4)
    n=np.asarray([x['n'] for x in rows]).reshape(-1,4)
    P=raw.mean(-1)
    d=dim(P)
    m=d.mean(0)
    frame=[comparison(np.delete(d,j,axis=0).mean(0)) for j in range(len(d))]
    probe=[comparison(dim(np.delete(raw,j,axis=-1).mean(-1)).mean(0)) for j in range(4)]
    return dict(**comparison(m),curve=m.tolist(),frame_peaks=d.max(2).tolist(),mean_probability_first=comparison(dim(P.mean(0))),
        peak_intervals=[[int(T[j]),int(T[j+1])] for j in m.argmax(1)],
        ratio_to_1_over_N_at_peak=[float((P[:,i,j]*n[:,i]).mean()) for i,j in enumerate(m.argmax(1))],
        max_same_scale_abs_difference=np.max(abs(m[2:]-m[:2].mean(0)),axis=1).tolist(),
        omit_frame=frame,omit_probe=probe)
data={k:summarize(z) for k,z in [('primary',A),('extra',B),('pooled',A+B)]}
for k,r in data.items():
    print(k,r['decision'],r['peaks'],r['contrast'],r['peak_intervals'])
    print('sensitivity',set(x['decision'] for x in r['omit_frame']+r['omit_probe']),np.round([x['contrast'] for x in r['omit_frame']+r['omit_probe']],3).tolist())
    print('max dist',r['max_same_scale_abs_difference'],'mean P first',r['mean_probability_first'])
with open('summary.json','x') as f:json.dump(data,f,indent=2)
with open('means.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow(['series','lo','hi','midpoint','H1','H2','H3','H4','H3_minus_calm','H4_minus_calm'])
    for tag,r in data.items():
        for i,x in enumerate(np.array(r['curve']).T):
            w.writerow([tag,T[i],T[i+1],S[i],*x,*(x[2:]-x[:2].mean())])
