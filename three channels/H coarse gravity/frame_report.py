"""Summarize saved per-layer records without altering or computing the locked scores."""
import json,numpy as np
from pathlib import Path
from lineage_frames import score_summary,read
def selection(phase,files,lo,hi,key,grade):
    data=[x for f in files for x in map(json.loads,open(f)) if x['phase']==phase and lo<x['t']<=hi]
    out={}
    for i in [1,2]:
        rows=[x for x in data if x['web']==i];assert [x['t'] for x in rows]==list(range(lo+1000,hi+1,1000))
        samples=[r for r in rows if r['t']%10000==0];assert len(samples)==10
        def arr(k):return [r[k] for r in samples if r[k] is not None]
        last=rows[-1]
        def avg(k):return float(np.mean(arr(k))) if arr(k) else None
        def count(idx):
            return [sum(x['baseline'][q][k] for x in samples for k in idx) for q in ['alive','top3','leading']]+[len(idx)*len(samples)]
        name='web'+str(i)
        z=dict(window=[lo,hi],positive_parity='even' if last['orientation']==1 else 'odd',
               measure_count=len(arr('distance_log100')),distance=avg('distance_log100'),peak=avg('peak_log100'),peak_interior=avg('interior_peak_log100'),
               distance_abs_mean=float(np.mean(np.abs(arr('distance_log100')))),peak_abs_mean=float(np.mean(np.abs(arr('peak_log100')))),
               distance_trace=arr('distance_log100'),peak_trace=arr('peak_log100'),
               endpoint={k:last[k] for k in ('all_previous','initial_hump','current_hump','early_high','early_low')},
               all_observations=count(range(40)),same_leaders_always=[j for j in range(40) if all(x['baseline']['leading'][j] for x in rows)],
               layers_with_leader_tie=last['tie'])
        if grade:
            p=score_summary(key);b=read(p)['branches'][name]
            z['locked']=dict(source=str(p),passes=b['passes'],L=b['shape'].get('stutter',{}).get('L'),R=b['gravity'].get('R'),excluded=b['gravity'].get('excluded'),width=b['shape'].get('est',{}).get('width'))
        out[name]=z
    return out
def summarize(final):
    ans={'16k measurement':selection('16',['frame_16.jsonl'],100000,200000,16,True),
         '32k settling':selection('32',['frame_32.jsonl'],120000,220000,32,False)}
    if final:
        ans['32k measurement']=selection('final',['frame_final.jsonl'],100000,200000,32,True)
    with open('lineage_'+('scored' if final else 'interim')+'.json','x') as f:json.dump(ans,f,indent=1)
    for phase,w in ans.items():
        for name,r in w.items():
            print(phase,name,r['positive_parity'],np.round([r['distance'],r['peak'],r['peak_interior'],r['distance_abs_mean'],r['peak_abs_mean']],2),r['endpoint'],r['same_leaders_always'],r.get('locked',{}),flush=True)
if __name__=='__main__':summarize(False)
